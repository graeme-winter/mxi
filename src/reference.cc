#include "reference.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>

#include "profile_model.hh"

namespace mxi {

namespace {
//: The least variance a measurement can have, in counts. A point with no
//: signal still carries the background's noise; anything smaller is a weight
//: this fit has no business trusting.
// A pixel's least variance in the fit, counts: 0.001 since October, 0.05
// before (docs/outstanding.md, item 61). Settable for comparison.
double g_least_variance = 0.001;
// The least a pixel's variance can be for its WEIGHT in the fit: 0.05. The
// fit's weights need not be the inverse variances, only robust; at 0.001 a
// near-empty background let a strong spot's far tail pixels, fifty times
// the weight, pull its fit about -- Graeme's small-molecule set, R merge
// 0.036 to 0.069 (item 61). The variance reported is the fit's true one
// whatever the weights: sum(p^2 w^2 V) / sum(p^2 w)^2, V on the floor above.
double g_weight_floor = 0.05;
} // namespace

namespace {

//: Which grid cells each pixel of a shoebox reaches, and how many of its
//: subdivisions reach each: for pixel k, entries [start[k], start[k + 1]).
//:
//: The geometry both transforms share, in one place so that the two cannot
//: drift. eps1 and eps2 are computed at the pixel CORNERS and interpolated
//: within each pixel -- (nx + 1)(ny + 1) calls to epsilon_of rather than 25 nx
//: ny -- and a subdivision within a thousandth of a cell of a boundary is done
//: exactly. Interpolation alone is good to about 1e-7 degrees and put a
//: subdivision across a boundary in 147 of 3000 real boxes; with the guard the
//: cells are the direct computation's.
// (PixelCells is in reference.hh, so that a box's cells can be kept.)

//: floor(t), exactly: truncating to an integer and back, one less where that
//: rounded up. On x86-64 built for the baseline instruction set std::floor is a
//: call into libm -- rounding instructions came with SSE4.1 -- and pixel_cells
//: took two a subdivision, some 540 million on a 300 image sweep. Equal to
//: std::floor for every finite t below 2^53 in size, which is all a grid
//: coordinate can be; anything else goes to std::floor.
inline double exact_floor(double t) {
  if (!(std::abs(t) < 4.0e15))
    return std::floor(t);
  const double f = static_cast<double>(static_cast<std::int64_t>(t));
  return f > t ? f - 1.0 : f;
}

PixelCells pixel_cells(const Experiment &e, const KabschFrame &frame,
                       const Panel &p, const Shoebox &box, std::int32_t sub,
                       std::int32_t side, double span_d, double step_d,
                       double phi_calculated) {
  const std::int32_t nx = box.nx(), ny = box.ny();
  const std::size_t cw = static_cast<std::size_t>(nx) + 1;
  std::vector<double> c1(cw * (static_cast<std::size_t>(ny) + 1));
  std::vector<double> c2(c1.size());
  for (std::int32_t cy = 0; cy <= ny; ++cy) {
    const double py = static_cast<double>(box.bbox[2] + cy);
    for (std::int32_t cx = 0; cx <= nx; ++cx) {
      const double px = static_cast<double>(box.bbox[0] + cx);
      const Epsilon eps =
          epsilon_of(e, frame, p, px, py, phi_calculated, phi_calculated);
      const std::size_t at =
          static_cast<std::size_t>(cy) * cw + static_cast<std::size_t>(cx);
      c1[at] = eps.e1;
      c2[at] = eps.e2;
    }
  }
  const std::size_t pixels =
      static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
  PixelCells out;
  out.start.assign(pixels + 1, 0);
  out.cell.reserve(pixels * 4);
  out.hits.reserve(pixels * 4);
  // The bilinear weights depend only on where a subdivision sits in its pixel,
  // so they are formed once a box, not once a pixel -- each product exactly as
  // the sum below used to form it, (1 - u)(1 - v) and so on, so the sums and
  // their rounding are unchanged.
  const std::size_t subs =
      static_cast<std::size_t>(sub) * static_cast<std::size_t>(sub);
  std::vector<double> w00(subs), w10(subs), w01(subs), w11(subs), uu(subs),
      vv(subs);
  for (std::int32_t sy = 0; sy < sub; ++sy) {
    const double v = (static_cast<double>(sy) + 0.5) / static_cast<double>(sub);
    for (std::int32_t sx = 0; sx < sub; ++sx) {
      const double u =
          (static_cast<double>(sx) + 0.5) / static_cast<double>(sub);
      const std::size_t n =
          static_cast<std::size_t>(sy) * static_cast<std::size_t>(sub) +
          static_cast<std::size_t>(sx);
      w00[n] = (1.0 - u) * (1.0 - v);
      w10[n] = u * (1.0 - v);
      w01[n] = (1.0 - u) * v;
      w11[n] = u * v;
      uu[n] = u;
      vv[n] = v;
    }
  }
  // A pixel's cells, gathered locally in order of first appearance, as the
  // output list used to be searched and grown; at most one a subdivision.
  std::vector<std::uint32_t> ids(subs);
  std::vector<std::uint16_t> counts(subs);
  std::vector<double> ts1(subs), ts2(subs);
  for (std::int32_t y = 0; y < ny; ++y) {
    for (std::int32_t x = 0; x < nx; ++x) {
      const std::size_t k =
          static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
          static_cast<std::size_t>(x);
      out.start[k] = static_cast<std::uint32_t>(out.cell.size());
      const std::size_t a00 =
          static_cast<std::size_t>(y) * cw + static_cast<std::size_t>(x);
      const std::size_t a10 = a00 + 1, a01 = a00 + cw, a11 = a01 + 1;
      const double c1_00 = c1[a00], c1_10 = c1[a10], c1_01 = c1[a01],
                   c1_11 = c1[a11];
      const double c2_00 = c2[a00], c2_10 = c2[a10], c2_01 = c2[a01],
                   c2_11 = c2[a11];
      // First the arithmetic alone, every subdivision of the pixel, in a loop
      // with no branches for the compiler to vectorise; then the boundary
      // test and the counting. The expressions are the ones they were.
      for (std::size_t n = 0; n < subs; ++n) {
        const double e1 =
            w00[n] * c1_00 + w10[n] * c1_10 + w01[n] * c1_01 + w11[n] * c1_11;
        const double e2 =
            w00[n] * c2_00 + w10[n] * c2_10 + w01[n] * c2_01 + w11[n] * c2_11;
        // (e + span) / step once for each, for the boundary test and for the
        // cell: it was computed twice, and a division is the cost.
        ts1[n] = (e1 + span_d) / step_d;
        ts2[n] = (e2 + span_d) / step_d;
      }
      std::size_t found = 0;
      for (std::size_t n = 0; n < subs; ++n) {
        double t1 = ts1[n], t2 = ts2[n];
        double e1 = 0.0, e2 = 0.0;
        double f1 = exact_floor(t1), f2 = exact_floor(t2);
        const double r1 = t1 - f1, r2 = t2 - f2;
        if (std::min(r1, 1.0 - r1) < 1e-3 || std::min(r2, 1.0 - r2) < 1e-3) {
          const Epsilon eps = epsilon_of(
              e, frame, p, static_cast<double>(box.bbox[0] + x) + uu[n],
              static_cast<double>(box.bbox[2] + y) + vv[n], phi_calculated,
              phi_calculated);
          e1 = eps.e1;
          e2 = eps.e2;
          t1 = (e1 + span_d) / step_d;
          t2 = (e2 + span_d) / step_d;
          f1 = exact_floor(t1);
          f2 = exact_floor(t2);
        }
        const std::int32_t i1 = static_cast<std::int32_t>(f1);
        const std::int32_t i2 = static_cast<std::int32_t>(f2);
        if (i1 < 0 || i1 >= side || i2 < 0 || i2 >= side)
          continue;
        const std::uint32_t id = static_cast<std::uint32_t>(i2 * side + i1);
        std::size_t q = 0;
        while (q < found && ids[q] != id)
          ++q;
        if (q == found) {
          ids[found] = id;
          counts[found] = 0;
          ++found;
        }
        ++counts[q];
      }
      for (std::size_t q = 0; q < found; ++q) {
        out.cell.push_back(ids[q]);
        out.hits.push_back(counts[q]);
      }
    }
  }
  out.start[pixels] = static_cast<std::uint32_t>(out.cell.size());
  return out;
}

//: The eps3 planes one image of the box overlaps, each with the fraction of
//: the image's eps3 range that falls in it. `spans` is false when the image
//: covers no eps3 range at all, which the direct transforms skip entirely --
//: as distinct from an image that spans a range but meets no plane of the grid,
//: which still counts toward how much of the reflection lies outside it.
struct Planes {
  bool spans = false;
  std::vector<std::pair<std::int32_t, double>> planes; // j, overlap / e3 range
};

Planes plane_weights(const Experiment &e, const KabschFrame &frame,
                     const Shoebox &box, std::int32_t z, std::int32_t side,
                     double span_m, double step_m, double phi_calculated) {
  Planes out;
  const double osc = Scan::radians(e.scan.osc_width);
  const double image = static_cast<double>(box.bbox[4] + z);
  const double phi_low = Scan::radians(e.scan.osc_start) +
                         (image - static_cast<double>(e.scan.z_offset)) * osc;
  const double phi_high = phi_low + osc;
  double e3_low = Scan::degrees(frame.e3_zeta * (phi_low - phi_calculated));
  double e3_high = Scan::degrees(frame.e3_zeta * (phi_high - phi_calculated));
  if (e3_low > e3_high)
    std::swap(e3_low, e3_high);
  const double e3_span = e3_high - e3_low;
  if (!(e3_span > 0.0))
    return out;
  out.spans = true;
  const std::int32_t j_low =
      static_cast<std::int32_t>(std::floor((e3_low + span_m) / step_m));
  const std::int32_t j_high =
      static_cast<std::int32_t>(std::floor((e3_high + span_m) / step_m));
  for (std::int32_t j = std::max(j_low, 0); j <= std::min(j_high, side - 1);
       ++j) {
    const double plane_low = -span_m + static_cast<double>(j) * step_m;
    const double plane_high = plane_low + step_m;
    const double overlap =
        std::min(e3_high, plane_high) - std::max(e3_low, plane_low);
    if (overlap > 0.0)
      out.planes.emplace_back(j, overlap / e3_span);
  }
  return out;
}

} // namespace

Transformed transform_shoebox_direct(const Experiment &e, const Shoebox &box,
                                     const Vec3 &s1, double phi_calculated,
                                     const GridSpec &spec) {
  Transformed out;
  if (box.panel < 0 ||
      static_cast<std::size_t>(box.panel) >= e.detector.size()) {
    return out;
  }
  if (spec.subdivisions < 1)
    return out;
  const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
  const KabschFrame frame = kabsch_frame(e, s1);
  if (!frame.valid)
    return out;

  const std::int32_t side = spec.side();
  const double span_d = spec.half_width * spec.sigma_d;
  const double span_m = spec.half_width * spec.sigma_m;
  if (!(span_d > 0.0) || !(span_m > 0.0))
    return out;
  const double step_d = 2.0 * span_d / static_cast<double>(side);
  const double step_m = 2.0 * span_m / static_cast<double>(side);
  const double osc = Scan::radians(e.scan.osc_width);
  const double share =
      1.0 / static_cast<double>(spec.subdivisions * spec.subdivisions);

  out.data.assign(spec.size(), 0.0);
  out.background.assign(spec.size(), 0.0);
  out.coverage.assign(spec.size(), 0.0);
  double inside = 0.0;
  double total = 0.0;

  // eps1 and eps2 depend only on where a subdivision sits on the detector, so
  // the subdivided face is computed once rather than once per image. With five
  // subdivisions and eight images that is 88000 evaluations of a mapping with
  // an exp() in it per reflection, against 11000 -- and it was 215 seconds of
  // a 234 second run before this.
  const std::int32_t fine_x = box.nx() * spec.subdivisions;
  const std::int32_t fine_y = box.ny() * spec.subdivisions;
  std::vector<std::int32_t> face_i1(static_cast<std::size_t>(fine_x) *
                                    static_cast<std::size_t>(fine_y));
  std::vector<std::int32_t> face_i2(face_i1.size());
  {
    // phi does not matter for eps1 and eps2, so any value in the box will do;
    // the reflection's own is the natural one.
    for (std::int32_t fy = 0; fy < fine_y; ++fy) {
      const double py = static_cast<double>(box.bbox[2]) +
                        (static_cast<double>(fy) + 0.5) /
                            static_cast<double>(spec.subdivisions);
      for (std::int32_t fx = 0; fx < fine_x; ++fx) {
        const double px = static_cast<double>(box.bbox[0]) +
                          (static_cast<double>(fx) + 0.5) /
                              static_cast<double>(spec.subdivisions);
        const Epsilon eps =
            epsilon_of(e, frame, p, px, py, phi_calculated, phi_calculated);
        const std::size_t at =
            static_cast<std::size_t>(fy) * static_cast<std::size_t>(fine_x) +
            static_cast<std::size_t>(fx);
        face_i1[at] =
            static_cast<std::int32_t>(std::floor((eps.e1 + span_d) / step_d));
        face_i2[at] =
            static_cast<std::int32_t>(std::floor((eps.e2 + span_d) / step_d));
      }
    }
  }

  for (std::int32_t z = 0; z < box.nz(); ++z) {
    const double image = static_cast<double>(box.bbox[4] + z);
    const double phi_low = Scan::radians(e.scan.osc_start) +
                           (image - static_cast<double>(e.scan.z_offset)) * osc;
    const double phi_high = phi_low + osc;
    // eps3 runs backwards in phi where zeta is negative, so the ends are
    // sorted rather than assumed ordered: a reflection on the other side of
    // the rotation axis would otherwise contribute nothing at all.
    double e3_low = Scan::degrees(frame.e3_zeta * (phi_low - phi_calculated));
    double e3_high = Scan::degrees(frame.e3_zeta * (phi_high - phi_calculated));
    if (e3_low > e3_high)
      std::swap(e3_low, e3_high);
    const double e3_span = e3_high - e3_low;
    if (!(e3_span > 0.0))
      continue;

    for (std::int32_t y = 0; y < box.ny(); ++y) {
      for (std::int32_t x = 0; x < box.nx(); ++x) {
        const std::size_t at = box.at(x, y, z);
        // A masked voxel is no measurement at all, not a zero one: it must not
        // reach the grid as a count and must not claim coverage there either,
        // or a module gap becomes a hole in the profile.
        // Validity, not the whole mask. A bad pixel keeps its region flag so
        // that the fit knows part of the reflection is missing, so testing the
        // mask against zero stopped excluding them -- and they went onto the
        // grid as genuine zeroes, which is a hole in every profile learned
        // from a reflection that crosses a module gap.
        if ((box.mask[at] & shoebox_mask::kValid) == 0)
          continue;
        const double count = static_cast<double>(box.data[at]);
        const double back = static_cast<double>(box.background[at]);
        // What counts as "inside" is the SIGNAL in the foreground, not every
        // count in the box. The box is 1.9 times wider than the foreground on
        // the detector so that it has a background rim, and the grid spans the
        // foreground -- so the rim lies outside the grid by construction, and
        // measuring against every count made every reflection look as though
        // it mostly missed. That rejected all but 8 of 20472 as unfit to learn
        // from.
        if (box.mask[at] & shoebox_mask::kForeground) {
          total += std::max(count - back, 0.0);
        }

        for (std::int32_t sy = 0; sy < spec.subdivisions; ++sy) {
          for (std::int32_t sx = 0; sx < spec.subdivisions; ++sx) {
            const std::size_t on_face =
                static_cast<std::size_t>(y * spec.subdivisions + sy) *
                    static_cast<std::size_t>(fine_x) +
                static_cast<std::size_t>(x * spec.subdivisions + sx);
            const std::int32_t i1 = face_i1[on_face];
            const std::int32_t i2 = face_i2[on_face];
            if (i1 < 0 || i1 >= side || i2 < 0 || i2 >= side)
              continue;

            // One image covers a RANGE of eps3, which is shared between the
            // grid planes it overlaps in proportion to the overlap. A whole
            // image dropped into one plane is what makes a rocking curve look
            // like a step.
            const std::int32_t j_low = static_cast<std::int32_t>(
                std::floor((e3_low + span_m) / step_m));
            const std::int32_t j_high = static_cast<std::int32_t>(
                std::floor((e3_high + span_m) / step_m));
            for (std::int32_t j = std::max(j_low, 0);
                 j <= std::min(j_high, side - 1); ++j) {
              const double plane_low =
                  -span_m + static_cast<double>(j) * step_m;
              const double plane_high = plane_low + step_m;
              const double overlap =
                  std::min(e3_high, plane_high) - std::max(e3_low, plane_low);
              if (!(overlap > 0.0))
                continue;
              const double weight = share * (overlap / e3_span);
              const std::size_t into = spec.at(i1, i2, j);
              out.data[into] += weight * count;
              out.background[into] += weight * back;
              out.coverage[into] += weight;
              if (box.mask[at] & shoebox_mask::kForeground) {
                inside += weight * std::max(count - back, 0.0);
              }
            }
          }
        }
      }
    }
  }
  out.outside = total > 0.0 ? 1.0 - inside / total : 1.0;
  out.valid = true;
  return out;
}

Transformed transform_shoebox(const Experiment &e, const Shoebox &box,
                              const Vec3 &s1, double phi_calculated,
                              const GridSpec &spec, PixelCells *cells_out) {
  // transform_shoebox_direct's answer, tested against it, faster two ways.
  // The face through pixel_cells: 49 per cent of the direct version's time
  // was epsilon_of for every subdivision. And the voxels: every valid voxel
  // ran twenty-five subdivisions times its planes, writing three grid arrays
  // each time, where the subdivisions of a pixel reach one to four cells --
  // so each reached cell is written once, with the count of subdivisions that
  // reached it.
  Transformed out;
  if (box.panel < 0 ||
      static_cast<std::size_t>(box.panel) >= e.detector.size()) {
    return out;
  }
  if (spec.subdivisions < 1)
    return out;
  const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
  const KabschFrame frame = kabsch_frame(e, s1);
  if (!frame.valid)
    return out;
  const std::int32_t side = spec.side();
  const double span_d = spec.half_width * spec.sigma_d;
  const double span_m = spec.half_width * spec.sigma_m;
  if (!(span_d > 0.0) || !(span_m > 0.0))
    return out;
  const double step_d = 2.0 * span_d / static_cast<double>(side);
  const double step_m = 2.0 * span_m / static_cast<double>(side);
  const double share =
      1.0 / static_cast<double>(spec.subdivisions * spec.subdivisions);
  const std::size_t slice =
      static_cast<std::size_t>(side) * static_cast<std::size_t>(side);

  out.data.assign(spec.size(), 0.0);
  out.background.assign(spec.size(), 0.0);
  out.coverage.assign(spec.size(), 0.0);
  double inside = 0.0;
  double total = 0.0;

  PixelCells local;
  PixelCells &cells = cells_out ? *cells_out : local;
  cells = pixel_cells(e, frame, p, box, spec.subdivisions, side, span_d, step_d,
                      phi_calculated);
  const std::int32_t nx = box.nx(), ny = box.ny();
  for (std::int32_t z = 0; z < box.nz(); ++z) {
    const Planes planes =
        plane_weights(e, frame, box, z, side, span_m, step_m, phi_calculated);
    if (!planes.spans)
      continue;
    for (std::int32_t y = 0; y < ny; ++y) {
      for (std::int32_t x = 0; x < nx; ++x) {
        const std::size_t at = box.at(x, y, z);
        // Validity, not the whole mask: a bad pixel keeps its region bit.
        if ((box.mask[at] & shoebox_mask::kValid) == 0)
          continue;
        const double count = static_cast<double>(box.data[at]);
        const double back = static_cast<double>(box.background[at]);
        const bool foreground = (box.mask[at] & shoebox_mask::kForeground) != 0;
        const double signal = std::max(count - back, 0.0);
        if (foreground)
          total += signal;
        const std::size_t k =
            static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
            static_cast<std::size_t>(x);
        for (std::uint32_t q = cells.start[k]; q < cells.start[k + 1]; ++q) {
          const double reach = share * static_cast<double>(cells.hits[q]);
          for (const auto &plane : planes.planes) {
            const double weight = reach * plane.second;
            const std::size_t into =
                static_cast<std::size_t>(plane.first) * slice + cells.cell[q];
            out.data[into] += weight * count;
            out.background[into] += weight * back;
            out.coverage[into] += weight;
            if (foreground)
              inside += weight * signal;
          }
        }
      }
    }
  }
  out.outside = total > 0.0 ? 1.0 - inside / total : 1.0;
  out.valid = true;
  return out;
}

namespace {

//: Where a coordinate sits in a division, in units of cells, measured from the
//: centre of the first cell. Cell centres are then at 0, 1, 2, ...
double cell_position(double value, double size, std::int32_t divisions) {
  const double n = static_cast<double>(std::max(divisions, 1));
  const double extent = size > 0.0 ? size : 1.0;
  return std::clamp(value / extent * n - 0.5, 0.0, n - 1.0);
}

} // namespace

std::size_t ReferenceProfiles::index_of(std::size_t which_panel,
                                        std::int32_t block, std::int32_t j,
                                        std::int32_t i) const {
  const std::size_t d = static_cast<std::size_t>(std::max(divisions, 1));
  const std::size_t b = static_cast<std::size_t>(std::max(blocks, 1));
  const std::size_t panel = std::min(which_panel, panels - 1);
  const std::size_t bl =
      static_cast<std::size_t>(std::clamp(block, 0, std::max(blocks, 1) - 1));
  const std::size_t jj =
      static_cast<std::size_t>(std::clamp(j, 0, std::max(divisions, 1) - 1));
  const std::size_t ii =
      static_cast<std::size_t>(std::clamp(i, 0, std::max(divisions, 1) - 1));
  return ((panel * b + bl) * d + jj) * d + ii;
}

std::vector<double>
profile_on_pixels_direct(const Experiment &e, const Shoebox &box,
                         const Vec3 &s1, double phi_calculated,
                         const GridSpec &spec,
                         const std::vector<double> &reference) {
  std::vector<double> out;
  if (box.panel < 0 ||
      static_cast<std::size_t>(box.panel) >= e.detector.size()) {
    return out;
  }
  if (reference.size() != spec.size() || spec.subdivisions < 1)
    return out;
  const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
  const KabschFrame frame = kabsch_frame(e, s1);
  if (!frame.valid)
    return out;

  const std::int32_t side = spec.side();
  const double span_d = spec.half_width * spec.sigma_d;
  const double span_m = spec.half_width * spec.sigma_m;
  if (!(span_d > 0.0) || !(span_m > 0.0))
    return out;
  const double step_d = 2.0 * span_d / static_cast<double>(side);
  const double step_m = 2.0 * span_m / static_cast<double>(side);
  const double osc = Scan::radians(e.scan.osc_width);
  const double share =
      1.0 / static_cast<double>(spec.subdivisions * spec.subdivisions);

  out.assign(box.size(), 0.0);

  // The subdivided face once, as the forward transform does: eps1 and eps2
  // depend only on where a subdivision sits on the detector.
  const std::int32_t fine_x = box.nx() * spec.subdivisions;
  const std::int32_t fine_y = box.ny() * spec.subdivisions;
  std::vector<std::int32_t> face_i1(static_cast<std::size_t>(fine_x) *
                                    static_cast<std::size_t>(fine_y));
  std::vector<std::int32_t> face_i2(face_i1.size());
  for (std::int32_t fy = 0; fy < fine_y; ++fy) {
    const double py = static_cast<double>(box.bbox[2]) +
                      (static_cast<double>(fy) + 0.5) /
                          static_cast<double>(spec.subdivisions);
    for (std::int32_t fx = 0; fx < fine_x; ++fx) {
      const double px = static_cast<double>(box.bbox[0]) +
                        (static_cast<double>(fx) + 0.5) /
                            static_cast<double>(spec.subdivisions);
      const Epsilon eps =
          epsilon_of(e, frame, p, px, py, phi_calculated, phi_calculated);
      const std::size_t at =
          static_cast<std::size_t>(fy) * static_cast<std::size_t>(fine_x) +
          static_cast<std::size_t>(fx);
      face_i1[at] =
          static_cast<std::int32_t>(std::floor((eps.e1 + span_d) / step_d));
      face_i2[at] =
          static_cast<std::int32_t>(std::floor((eps.e2 + span_d) / step_d));
    }
  }

  for (std::int32_t z = 0; z < box.nz(); ++z) {
    const double image = static_cast<double>(box.bbox[4] + z);
    const double phi_low = Scan::radians(e.scan.osc_start) +
                           (image - static_cast<double>(e.scan.z_offset)) * osc;
    const double phi_high = phi_low + osc;
    double e3_low = Scan::degrees(frame.e3_zeta * (phi_low - phi_calculated));
    double e3_high = Scan::degrees(frame.e3_zeta * (phi_high - phi_calculated));
    if (e3_low > e3_high)
      std::swap(e3_low, e3_high);
    const double e3_span = e3_high - e3_low;
    if (!(e3_span > 0.0))
      continue;

    for (std::int32_t y = 0; y < box.ny(); ++y) {
      for (std::int32_t x = 0; x < box.nx(); ++x) {
        const std::size_t at = box.at(x, y, z);
        // Every voxel, including ones with no measurement in them: the profile
        // is geometry and does not depend on whether the detector recorded
        // anything there. What is missing is the count, not the shape.
        double value = 0.0;
        for (std::int32_t sy = 0; sy < spec.subdivisions; ++sy) {
          for (std::int32_t sx = 0; sx < spec.subdivisions; ++sx) {
            const std::size_t on_face =
                static_cast<std::size_t>(y * spec.subdivisions + sy) *
                    static_cast<std::size_t>(fine_x) +
                static_cast<std::size_t>(x * spec.subdivisions + sx);
            const std::int32_t i1 = face_i1[on_face];
            const std::int32_t i2 = face_i2[on_face];
            if (i1 < 0 || i1 >= side || i2 < 0 || i2 >= side)
              continue;
            const std::int32_t j_low = static_cast<std::int32_t>(
                std::floor((e3_low + span_m) / step_m));
            const std::int32_t j_high = static_cast<std::int32_t>(
                std::floor((e3_high + span_m) / step_m));
            for (std::int32_t j = std::max(j_low, 0);
                 j <= std::min(j_high, side - 1); ++j) {
              const double plane_low =
                  -span_m + static_cast<double>(j) * step_m;
              const double plane_high = plane_low + step_m;
              const double overlap =
                  std::min(e3_high, plane_high) - std::max(e3_low, plane_low);
              if (!(overlap > 0.0))
                continue;
              value +=
                  share * (overlap / e3_span) * reference[spec.at(i1, i2, j)];
            }
          }
        }
        out[at] = value;
      }
    }
  }
  return out;
}

std::vector<double> profile_on_pixels(const Experiment &e, const Shoebox &box,
                                      const Vec3 &s1, double phi_calculated,
                                      const GridSpec &spec,
                                      const std::vector<double> &reference,
                                      const PixelCells *cells_in) {
  // profile_on_pixels_direct's answer, tested against it. The face through
  // pixel_cells, as transform_shoebox; and each image's eps3 planes blended
  // into one slice of the grid once, so that a voxel is its pixel's short list
  // of cells against that slice. It was 0.772 ms a box direct, 97 per cent of
  // profile fitting.
  std::vector<double> out;
  if (box.panel < 0 ||
      static_cast<std::size_t>(box.panel) >= e.detector.size()) {
    return out;
  }
  if (reference.size() != spec.size() || spec.subdivisions < 1)
    return out;
  const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
  const KabschFrame frame = kabsch_frame(e, s1);
  if (!frame.valid)
    return out;
  const std::int32_t side = spec.side();
  const double span_d = spec.half_width * spec.sigma_d;
  const double span_m = spec.half_width * spec.sigma_m;
  if (!(span_d > 0.0) || !(span_m > 0.0))
    return out;
  const double step_d = 2.0 * span_d / static_cast<double>(side);
  const double step_m = 2.0 * span_m / static_cast<double>(side);
  const double share =
      1.0 / static_cast<double>(spec.subdivisions * spec.subdivisions);
  const std::int32_t nx = box.nx(), ny = box.ny();
  out.assign(box.size(), 0.0);

  // The cells learning computed for this box, if it kept them -- the same
  // box, s1, phi and grid, so the same cells -- else computed here.
  const bool reuse =
      cells_in != nullptr &&
      cells_in->start.size() == static_cast<std::size_t>(box.nx()) *
                                        static_cast<std::size_t>(box.ny()) +
                                    1;
  PixelCells computed;
  if (!reuse)
    computed = pixel_cells(e, frame, p, box, spec.subdivisions, side, span_d,
                           step_d, phi_calculated);
  const PixelCells &cells = reuse ? *cells_in : computed;
  const std::size_t slice =
      static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
  std::vector<double> blended(slice);
  for (std::int32_t z = 0; z < box.nz(); ++z) {
    const Planes planes =
        plane_weights(e, frame, box, z, side, span_m, step_m, phi_calculated);
    if (!planes.spans || planes.planes.empty())
      continue;
    std::fill(blended.begin(), blended.end(), 0.0);
    for (const auto &plane : planes.planes) {
      const double *grid =
          reference.data() + static_cast<std::size_t>(plane.first) * slice;
      for (std::size_t q = 0; q < slice; ++q)
        blended[q] += plane.second * grid[q];
    }
    for (std::int32_t y = 0; y < ny; ++y) {
      for (std::int32_t x = 0; x < nx; ++x) {
        const std::size_t k =
            static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
            static_cast<std::size_t>(x);
        double value = 0.0;
        for (std::uint32_t q = cells.start[k]; q < cells.start[k + 1]; ++q) {
          value += static_cast<double>(cells.hits[q]) * blended[cells.cell[q]];
        }
        out[box.at(x, y, z)] = share * value;
      }
    }
  }
  return out;
}

void set_least_variance(double counts) { g_least_variance = counts; }
void set_weight_floor(double counts) { g_weight_floor = counts; }
double least_variance() { return g_least_variance; }

ProfileFit fit_on_pixels(const Shoebox &box,
                         const std::vector<double> &pixel_profile, double gain,
                         std::int32_t iterations) {
  ProfileFit out;
  if (pixel_profile.size() != box.size())
    return out;
  if (box.data.size() != box.size() || box.mask.size() != box.size())
    return out;
  if (box.background.size() != box.size())
    return out;

  // TWO SUMS, AND THE DIFFERENCE BETWEEN THEM IS THE POINT.
  //
  // `profile_sum` is over the WHOLE foreground, including voxels with no
  // measurement in them, because that is what the intensity is: the scale
  // times the whole profile. `seen` is over the ones that were measured, and
  // is what the fit is done against.
  //
  // Normalising by the seen part instead gives a reflection with a third of
  // its foreground in a module gap two thirds of its intensity -- which is the
  // one thing profile fitting exists to avoid. Leslie sections 6.7.2 and
  // 6.7.3: a fitted profile recovers a reflection whose pixels are missing or
  // saturated, and that is most of its value beyond the variance.
  double profile_sum = 0.0;
  double seen = 0.0;
  bool any_measured = false;
  for (std::size_t i = 0; i < box.size(); ++i) {
    if ((box.mask[i] & shoebox_mask::kForeground) == 0)
      continue;
    profile_sum += pixel_profile[i];
    if (box.mask[i] & shoebox_mask::kValid) {
      seen += pixel_profile[i];
      any_measured = true;
    }
  }
  // No foreground voxel measured at all -- the reflection wholly in a gap --
  // is said first, whatever the profile: it is the more useful reason, and
  // the mask alone shows it, so integration's device path, which has no
  // profile on the host, says the same of the same reflection (14 November).
  if (!any_measured) {
    out.why = FitFailure::foreground_masked;
    out.measured = 0.0;
    return out;
  }
  if (!(profile_sum > 0.0)) {
    out.why = FitFailure::profile_off_foreground;
    return out;
  }
  if (!(seen > 0.0)) {
    out.why = FitFailure::foreground_masked;
    out.measured = 0.0;
    return out;
  }
  out.measured = seen / profile_sum;

  double scale = 0.0;
  for (std::size_t i = 0; i < box.size(); ++i) {
    if ((box.mask[i] & shoebox_mask::kForeground) == 0)
      continue;
    if ((box.mask[i] & shoebox_mask::kValid) == 0)
      continue;
    scale += static_cast<double>(box.data[i]) -
             static_cast<double>(box.background[i]);
  }
  scale /= profile_sum;

  double variance = 0.0;
  double profile_over_v = 0.0, profile2_over_v = 0.0; // the last round's
  for (std::int32_t round = 0; round < std::max(iterations, 1); ++round) {
    double numerator = 0.0, denominator = 0.0, weight = 0.0, sandwich = 0.0;
    for (std::size_t i = 0; i < box.size(); ++i) {
      if ((box.mask[i] & shoebox_mask::kForeground) == 0)
        continue;
      if ((box.mask[i] & shoebox_mask::kValid) == 0)
        continue;
      const double b = static_cast<double>(box.background[i]);
      const double expected = b + std::max(scale, 0.0) * pixel_profile[i];
      const double w = 1.0 / std::max(gain * expected, gain * g_weight_floor);
      const double v = std::max(gain * expected, gain * g_least_variance);
      const double residual = static_cast<double>(box.data[i]) - b;
      const double p = pixel_profile[i];
      numerator += p * residual * w;
      denominator += p * p * w;
      weight += p * w;
      sandwich += p * p * w * w * v;
    }
    if (!(denominator > 0.0)) {
      out.why = FitFailure::degenerate;
      return out;
    }
    scale = numerator / denominator;
    variance = sandwich / (denominator * denominator);
    profile_over_v = weight;
    profile2_over_v = denominator;
    out.iterations = round + 1;
  }
  out.intensity = scale * profile_sum;
  out.variance = variance * profile_sum * profile_sum;

  // Leslie equation 34: the fitted variance has TWO parts, the fit itself and
  // the background. The background was estimated from n pixels and
  // subtracted under the foreground, and that uncertainty does not go away
  // because the foreground was weighted by a profile -- but it is carried
  // through the fit's weights, not as a sum carries it (below).
  //
  // Leaving it out made the fitted variance 0.32 of the summed one at high
  // resolution, and that was taken for a term forgotten; it was. Putting it in
  // as summation's (m/n) I_bg, though, overstated it: on insulin the weak
  // reflections' fitted deviations between equivalents then had variance 0.58
  // where the summed ones had 1.04. Carried through the weights they have
  // 1.04 too, and the fitted variance of the weakest is a quarter of the
  // summed -- which is what the deviations say it achieves.
  {
    double foreground = 0.0, background_pixels = 0.0, background_sum = 0.0;
    for (std::size_t i = 0; i < box.size(); ++i) {
      if ((box.mask[i] & shoebox_mask::kValid) == 0)
        continue;
      if (box.mask[i] & shoebox_mask::kForeground) {
        foreground += 1.0;
        background_sum += static_cast<double>(box.background[i]);
      } else if (box.mask[i] & shoebox_mask::kBackground) {
        background_pixels += 1.0;
      }
    }
    // The background's error is one number, delta, under every pixel: its
    // variance the mean background over the n pixels it was estimated from.
    // Through the fit it moves the intensity by delta times profile_sum
    // sum(p/v) / sum(p^2/v) -- not by delta times the m foreground pixels, as
    // it moves a sum. Taking summation's m^2 for it overstated the term by
    // (m sum(p^2/v) / (profile_sum sum(p/v)))^2, several times over for a
    // compact profile, and the weak reflections' fitted sigma with it: their
    // deviations between equivalents had variance 0.66 on insulin.
    if (background_pixels > 0.0 && foreground > 0.0 && profile2_over_v > 0.0) {
      const double mean_background = background_sum / foreground;
      const double carried = profile_sum * profile_over_v / profile2_over_v;
      out.variance +=
          gain * (mean_background / background_pixels) * carried * carried;
    }
    // With no signal: weights the background's, b alone -- the fit's variance
    // gain b P^2 / sum(p^2), and the background's term carried by P sum(p) /
    // sum(p^2) -- over the foreground pixels the fit used.
    if (foreground > 0.0) {
      const double mean_background = background_sum / foreground;
      double p1 = 0.0, p2 = 0.0;
      for (std::size_t i = 0; i < box.size(); ++i) {
        if ((box.mask[i] & shoebox_mask::kForeground) == 0 ||
            (box.mask[i] & shoebox_mask::kValid) == 0)
          continue;
        p1 += pixel_profile[i];
        p2 += pixel_profile[i] * pixel_profile[i];
      }
      if (p2 > 0.0) {
        const double b0 = std::max(mean_background, g_least_variance);
        out.variance_background = gain * b0 * profile_sum * profile_sum / p2;
        if (background_pixels > 0.0) {
          const double carried = profile_sum * p1 / p2;
          out.variance_background +=
              gain * (mean_background / background_pixels) * carried * carried;
        }
      }
    }
  }

  double n = 0.0, sp = 0.0, sd = 0.0, spp = 0.0, sdd = 0.0, spd = 0.0;
  for (std::size_t i = 0; i < box.size(); ++i) {
    if ((box.mask[i] & shoebox_mask::kForeground) == 0)
      continue;
    if ((box.mask[i] & shoebox_mask::kValid) == 0)
      continue;
    const double a = pixel_profile[i];
    const double b = static_cast<double>(box.data[i]) -
                     static_cast<double>(box.background[i]);
    n += 1.0;
    sp += a;
    sd += b;
    spp += a * a;
    sdd += b * b;
    spd += a * b;
  }
  if (n > 1.0) {
    const double cov = spd / n - (sp / n) * (sd / n);
    const double va = spp / n - (sp / n) * (sp / n);
    const double vb = sdd / n - (sd / n) * (sd / n);
    if (va > 0.0 && vb > 0.0)
      out.correlation = cov / std::sqrt(va * vb);
  }
  out.valid = true;
  return out;
}

std::size_t ReferenceProfiles::region_of(const Panel &panel,
                                         std::size_t which_panel,
                                         double px_fast, double px_slow,
                                         double z) const {
  const double fast_size =
      static_cast<double>(std::max<std::int64_t>(panel.image_size[0], 1));
  const double slow_size =
      static_cast<double>(std::max<std::int64_t>(panel.image_size[1], 1));
  const std::int32_t i = static_cast<std::int32_t>(
      std::lround(cell_position(px_fast, fast_size, divisions)));
  const std::int32_t j = static_cast<std::int32_t>(
      std::lround(cell_position(px_slow, slow_size, divisions)));
  const std::int32_t b = static_cast<std::int32_t>(std::lround(cell_position(
      z - first_image, std::max(last_image - first_image, 1.0), blocks)));
  return index_of(which_panel, b, j, i);
}

std::vector<Neighbour> neighbours_of(const ReferenceProfiles &reference,
                                     const Panel &panel,
                                     std::size_t which_panel, double px_fast,
                                     double px_slow, double z) {
  const double fast_size =
      static_cast<double>(std::max<std::int64_t>(panel.image_size[0], 1));
  const double slow_size =
      static_cast<double>(std::max<std::int64_t>(panel.image_size[1], 1));
  const double span =
      std::max(reference.last_image - reference.first_image, 1.0);

  const double x = cell_position(px_fast, fast_size, reference.divisions);
  const double y = cell_position(px_slow, slow_size, reference.divisions);
  const double t =
      cell_position(z - reference.first_image, span, reference.blocks);

  // The cell below and the one above, in each division, with the weight
  // falling linearly between their centres. At an edge both land on the same
  // cell and the weights add back to one there, which is the fallback rather
  // than a special case.
  const auto pair = [](double v, std::int32_t limit) {
    const std::int32_t low =
        std::clamp(static_cast<std::int32_t>(std::floor(v)), 0, limit - 1);
    const std::int32_t high = std::clamp(low + 1, 0, limit - 1);
    const double up = (high == low) ? 0.0 : v - static_cast<double>(low);
    return std::array<std::pair<std::int32_t, double>, 2>{
        std::pair<std::int32_t, double>{low, 1.0 - up},
        std::pair<std::int32_t, double>{high, up}};
  };

  const auto in_x = pair(x, std::max(reference.divisions, 1));
  const auto in_y = pair(y, std::max(reference.divisions, 1));
  const auto in_t = pair(t, std::max(reference.blocks, 1));

  std::vector<Neighbour> out;
  out.reserve(8);
  for (const auto &a : in_t) {
    for (const auto &b : in_y) {
      for (const auto &c : in_x) {
        const double weight = a.second * b.second * c.second;
        if (!(weight > 0.0))
          continue;
        const std::size_t region =
            reference.index_of(which_panel, a.first, b.first, c.first);
        // An edge can name the same cell twice; add rather than append, so the
        // weights still sum to one.
        bool merged = false;
        for (Neighbour &n : out) {
          if (n.region == region) {
            n.weight += weight;
            merged = true;
            break;
          }
        }
        if (!merged)
          out.push_back({region, weight});
      }
    }
  }
  return out;
}

std::vector<double> profile_at(const ReferenceProfiles &reference,
                               const Panel &panel, std::size_t which_panel,
                               double px_fast, double px_slow, double z) {
  std::vector<double> out(reference.spec.size(), 0.0);
  profile_at(reference, panel, which_panel, px_fast, px_slow, z,
             std::span<double>(out));
  return out;
}

bool profile_at(const ReferenceProfiles &reference, const Panel &panel,
                std::size_t which_panel, double px_fast, double px_slow,
                double z, std::span<double> out) {
  if (out.size() != reference.spec.size())
    return false;
  std::fill(out.begin(), out.end(), 0.0);
  const std::vector<Neighbour> near =
      neighbours_of(reference, panel, which_panel, px_fast, px_slow, z);
  double total = 0.0;
  for (const Neighbour &n : near) {
    if (n.region >= reference.profile.size())
      continue;
    const std::vector<double> &p = reference.profile[n.region];
    if (p.size() != out.size())
      continue;
    for (std::size_t i = 0; i < out.size(); ++i)
      out[i] += n.weight * p[i];
    total += n.weight;
  }
  if (!(total > 0.0))
    return true;
  double sum = 0.0;
  for (double v : out)
    sum += v;
  if (sum > 0.0) {
    for (double &v : out)
      v /= sum;
  }
  return true;
}

ReferenceProfiles make_reference(const GridSpec &spec, std::int32_t divisions,
                                 std::int32_t blocks, std::size_t panels,
                                 double first_image, double last_image) {
  ReferenceProfiles out;
  out.spec = spec;
  out.divisions = std::max(divisions, 1);
  out.blocks = std::max(blocks, 1);
  out.panels = std::max<std::size_t>(panels, 1);
  out.first_image = first_image;
  out.last_image = std::max(last_image, first_image + 1.0);
  out.profile.assign(out.region_count(), std::vector<double>(spec.size(), 0.0));
  out.spots.assign(out.region_count(), 0);
  return out;
}

bool add_reference(ReferenceProfiles *reference, std::size_t region,
                   const Transformed &t) {
  if (reference == nullptr || !t.valid)
    return false;
  if (region >= reference->profile.size())
    return false;
  if (t.data.size() != reference->spec.size())
    return false;

  // Normalised to unit sum, so the profile is the average shape rather than
  // the average spot: without this a single strong reflection outvotes a
  // hundred weak ones and the profile is that reflection's.
  double sum = 0.0;
  for (std::size_t i = 0; i < t.data.size(); ++i) {
    sum += t.data[i] - t.background[i];
  }
  if (!(sum > 0.0))
    return false;
  std::vector<double> &into = reference->profile[region];
  // A cell made on first use: integration's partial sets start empty and
  // hold only the cells their reflections reach (mxi_integrate, learning).
  if (into.empty())
    into.assign(t.data.size(), 0.0);
  for (std::size_t i = 0; i < t.data.size(); ++i) {
    into[i] += (t.data[i] - t.background[i]) / sum;
  }
  ++reference->spots[region];
  return true;
}

std::int32_t block_of_cell(const ReferenceProfiles &reference,
                           std::size_t cell) {
  const std::size_t d =
      static_cast<std::size_t>(std::max(reference.divisions, 1));
  const std::size_t b = static_cast<std::size_t>(std::max(reference.blocks, 1));
  return static_cast<std::int32_t>((cell / (d * d)) % b);
}

bool block_average(const ReferenceProfiles &reference, std::int32_t block,
                   std::vector<double> *average) {
  const std::size_t n = reference.spec.size();
  average->assign(n, 0.0);
  bool any = false;
  for (std::size_t r = 0; r < reference.profile.size(); ++r) {
    if (block_of_cell(reference, r) != block || reference.spots[r] == 0)
      continue;
    for (std::size_t i = 0; i < n; ++i)
      (*average)[i] += reference.profile[r][i];
    any = true;
  }
  double whole = 0.0;
  for (double v : *average)
    whole += v;
  if (!(whole > 0.0))
    return false;
  for (double &v : *average)
    v /= whole;
  return any;
}

void finalise_block(ReferenceProfiles *reference, std::int32_t block,
                    std::size_t least, const std::vector<double> &average) {
  for (std::size_t r = 0; r < reference->profile.size(); ++r) {
    if (block_of_cell(*reference, r) != block)
      continue;
    if (reference->spots[r] < least) {
      reference->profile[r] = average;
      continue;
    }
    double sum = 0.0;
    for (double v : reference->profile[r])
      sum += v;
    if (!(sum > 0.0)) {
      reference->profile[r] = average;
      continue;
    }
    for (double &v : reference->profile[r])
      v /= sum;
  }
}

void finalise_reference(ReferenceProfiles *reference, std::size_t least) {
  if (reference == nullptr)
    return;
  const std::int32_t blocks = std::max(reference->blocks, 1);
  // Every block's average first, from the counts as learned, before any cell is
  // normalised.
  std::vector<std::vector<double>> average(static_cast<std::size_t>(blocks));
  std::vector<bool> has(static_cast<std::size_t>(blocks), false);
  for (std::int32_t b = 0; b < blocks; ++b)
    has[static_cast<std::size_t>(b)] =
        block_average(*reference, b, &average[static_cast<std::size_t>(b)]);
  for (std::int32_t b = 0; b < blocks; ++b) {
    // An empty block borrows the nearest earlier block with spots, else the
    // nearest later one: earlier first, so that a block finalised as the
    // images stream past never waits for more than its own reflections, unless
    // every block before it is empty.
    std::int32_t from = -1;
    for (std::int32_t k = b; k >= 0 && from < 0; --k)
      if (has[static_cast<std::size_t>(k)])
        from = k;
    for (std::int32_t k = b + 1; k < blocks && from < 0; ++k)
      if (has[static_cast<std::size_t>(k)])
        from = k;
    const std::vector<double> none(reference->spec.size(), 0.0);
    finalise_block(reference, b, least,
                   from >= 0 ? average[static_cast<std::size_t>(from)] : none);
  }
  reference->finalised = true;
}

ProfileFit fit_profile(const std::vector<double> &reference,
                       const Transformed &t, double gain,
                       std::int32_t iterations) {
  ProfileFit out;
  if (!t.valid || reference.size() != t.data.size())
    return out;

  double profile_sum = 0.0;
  for (double v : reference)
    profile_sum += v;
  if (!(profile_sum > 0.0))
    return out;

  // A first guess from the plain sum, to weight the first round with.
  double scale = 0.0;
  for (std::size_t i = 0; i < t.data.size(); ++i) {
    if (t.coverage[i] > 0.0)
      scale += t.data[i] - t.background[i];
  }
  scale /= profile_sum;

  double variance = 0.0;
  for (std::int32_t round = 0; round < std::max(iterations, 1); ++round) {
    double numerator = 0.0;
    double denominator = 0.0;
    double sandwich = 0.0; // sum(p^2 w^2 V): the variance whatever the weights
    for (std::size_t i = 0; i < t.data.size(); ++i) {
      // A grid point no pixel reached is not a measurement and cannot be
      // fitted to. Counting it as an observed zero pulls every intensity down.
      if (!(t.coverage[i] > 0.0))
        continue;
      // The Poisson variance of what the model says should be there. Using the
      // OBSERVED count instead biases the fit: a point that happened to record
      // nothing would be given infinite weight.
      //
      // THE FLOOR IS THE POINT. It was an epsilon, 1e-6, and a grid point whose
      // expected counts are near zero then carries a weight of a million and
      // the fit does what those few points say. That is not hypothetical: 79 of
      // 19771 reflections came back fitted with the opposite sign to their
      // summed intensity, their sums having a median of 14845 -- the strongest
      // reflections in the dataset, fitted large and negative. Raising the
      // floor took that to none, and the agreement with DIALS from 0.379 to
      // 0.968, on the same data at the same resolution.
      //
      // Such points are ordinary here rather than pathological: the background
      // at a grid point is shared out in proportion to how much of a pixel
      // reached it, so a point at the edge of a spot's footprint has a
      // background of a ten-thousandth of a count and an expected value to
      // match.
      //
      // 0.05 counts is the least variance a measurement of anything is allowed
      // to have. It is arbitrary in the way a floor must be, and it is four
      // orders of magnitude away from the value that failed.
      //
      // The clamp on the scale below is NOT what fixed this -- it was measured
      // separately and moved 79 flips to 78. It stays because a negative
      // expected count is not a Poisson mean whatever else is true.
      const double expected =
          t.background[i] + std::max(scale, 0.0) * reference[i];
      // The weight on the 0.05 floor this was written for -- lowered with the
      // variance's in October, it had the same trouble (item 61) -- and the
      // variance on its own.
      const double w = 1.0 / std::max(gain * expected, gain * g_weight_floor);
      const double v = std::max(gain * expected, gain * g_least_variance);
      numerator += reference[i] * (t.data[i] - t.background[i]) * w;
      denominator += reference[i] * reference[i] * w;
      sandwich += reference[i] * reference[i] * w * w * v;
    }
    if (!(denominator > 0.0))
      return out;
    scale = numerator / denominator;
    variance = sandwich / (denominator * denominator);
    out.iterations = round + 1;
  }

  out.intensity = scale * profile_sum;
  out.variance = variance * profile_sum * profile_sum;

  // How well the profile actually describes this reflection.
  double n = 0.0, sp = 0.0, sd = 0.0, spp = 0.0, sdd = 0.0, spd = 0.0;
  for (std::size_t i = 0; i < t.data.size(); ++i) {
    if (!(t.coverage[i] > 0.0))
      continue;
    const double a = reference[i];
    const double b = t.data[i] - t.background[i];
    n += 1.0;
    sp += a;
    sd += b;
    spp += a * a;
    sdd += b * b;
    spd += a * b;
  }
  if (n > 1.0) {
    const double cov = spd / n - (sp / n) * (sd / n);
    const double va = spp / n - (sp / n) * (sp / n);
    const double vb = sdd / n - (sd / n) * (sd / n);
    if (va > 0.0 && vb > 0.0)
      out.correlation = cov / std::sqrt(va * vb);
  }
  out.valid = true;
  return out;
}

namespace {

// The inverse of a small symmetric matrix, by Gauss-Jordan with partial
// pivoting; false where a pivot vanishes against the matrix's scale.
bool invert(std::vector<double> a, std::size_t n, std::vector<double> *out) {
  std::vector<double> inv(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    inv[i * n + i] = 1.0;
  double scale = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    scale = std::max(scale, std::abs(a[i * n + i]));
  if (!(scale > 0.0))
    return false;
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t pivot = col;
    for (std::size_t r = col + 1; r < n; ++r)
      if (std::abs(a[r * n + col]) > std::abs(a[pivot * n + col]))
        pivot = r;
    if (!(std::abs(a[pivot * n + col]) > 1e-10 * scale))
      return false;
    for (std::size_t q = 0; q < n; ++q) {
      std::swap(a[col * n + q], a[pivot * n + q]);
      std::swap(inv[col * n + q], inv[pivot * n + q]);
    }
    const double d = a[col * n + col];
    for (std::size_t q = 0; q < n; ++q) {
      a[col * n + q] /= d;
      inv[col * n + q] /= d;
    }
    for (std::size_t r = 0; r < n; ++r) {
      if (r == col)
        continue;
      const double f = a[r * n + col];
      if (f == 0.0)
        continue;
      for (std::size_t q = 0; q < n; ++q) {
        a[r * n + q] -= f * a[col * n + q];
        inv[r * n + q] -= f * inv[col * n + q];
      }
    }
  }
  *out = std::move(inv);
  return true;
}

} // namespace

std::vector<ProfileFit> fit_together(const std::vector<OverlapMember> &members,
                                     double gain, std::int32_t iterations) {
  const std::size_t k_n = members.size();
  std::vector<ProfileFit> out(k_n);
  if (k_n == 0)
    return out;
  for (const OverlapMember &m : members) {
    const Shoebox *b = m.box;
    if (b == nullptr || m.profile.size() != b->size() ||
        b->data.size() != b->size() || b->mask.size() != b->size() ||
        b->background.size() != b->size())
      return out; // each invalid, why none: the caller's inputs
  }

  // Each member's profile over its own WHOLE foreground (its intensity) and
  // over what of it was measured, as fit_on_pixels.
  std::vector<double> profile_sum(k_n, 0.0), seen(k_n, 0.0);
  for (std::size_t k = 0; k < k_n; ++k) {
    const Shoebox &b = *members[k].box;
    bool any_measured = false;
    for (std::size_t i = 0; i < b.size(); ++i) {
      if ((b.mask[i] & shoebox_mask::kForeground) == 0)
        continue;
      profile_sum[k] += members[k].profile[i];
      if (b.mask[i] & shoebox_mask::kValid) {
        seen[k] += members[k].profile[i];
        any_measured = true;
      }
    }
    // As fit_on_pixels: no foreground measured said first.
    if (!any_measured) {
      for (ProfileFit &f : out)
        f.why = FitFailure::foreground_masked;
      return out;
    }
    if (!(profile_sum[k] > 0.0)) {
      for (ProfileFit &f : out)
        f.why = FitFailure::profile_off_foreground;
      return out;
    }
    if (!(seen[k] > 0.0)) {
      for (ProfileFit &f : out)
        f.why = FitFailure::foreground_masked;
      return out;
    }
  }

  // The union of the members' measured foregrounds, voxel by voxel: its
  // counts, its background -- the mean of the boxes' that hold it -- and each
  // member's profile there, zero outside its box.
  struct Voxel {
    double data = 0.0, background = 0.0;
    std::vector<double> q;           // each member's profile here
    std::vector<std::uint8_t> holds; // whether each member's box holds it
    double n_boxes = 0.0;
  };
  std::map<std::array<std::int32_t, 3>, std::size_t> index;
  std::vector<Voxel> voxels;
  for (std::size_t k = 0; k < k_n; ++k) {
    const Shoebox &b = *members[k].box;
    for (std::int32_t z = b.bbox[4]; z < b.bbox[5]; ++z)
      for (std::int32_t y = b.bbox[2]; y < b.bbox[3]; ++y)
        for (std::int32_t x = b.bbox[0]; x < b.bbox[1]; ++x) {
          const std::size_t i =
              b.at(x - b.bbox[0], y - b.bbox[2], z - b.bbox[4]);
          const std::uint8_t m = b.mask[i];
          if ((m & shoebox_mask::kForeground) && (m & shoebox_mask::kValid) &&
              index.find({z, y, x}) == index.end()) {
            index[{z, y, x}] = voxels.size();
            Voxel v;
            v.data = static_cast<double>(b.data[i]);
            v.q.assign(k_n, 0.0);
            v.holds.assign(k_n, 0);
            voxels.push_back(std::move(v));
          }
        }
  }
  for (std::size_t k = 0; k < k_n; ++k) {
    const Shoebox &b = *members[k].box;
    for (std::int32_t z = b.bbox[4]; z < b.bbox[5]; ++z)
      for (std::int32_t y = b.bbox[2]; y < b.bbox[3]; ++y)
        for (std::int32_t x = b.bbox[0]; x < b.bbox[1]; ++x) {
          const auto found = index.find({z, y, x});
          if (found == index.end())
            continue;
          const std::size_t i =
              b.at(x - b.bbox[0], y - b.bbox[2], z - b.bbox[4]);
          Voxel &v = voxels[found->second];
          v.q[k] = members[k].profile[i];
          v.holds[k] = 1;
          v.background += static_cast<double>(b.background[i]);
          v.n_boxes += 1.0;
        }
  }
  for (Voxel &v : voxels)
    v.background /= std::max(v.n_boxes, 1.0);

  // The start: each member's own foreground summed, as fit_on_pixels starts.
  std::vector<double> scale(k_n, 0.0);
  for (std::size_t k = 0; k < k_n; ++k) {
    const Shoebox &b = *members[k].box;
    for (std::size_t i = 0; i < b.size(); ++i)
      if ((b.mask[i] & shoebox_mask::kForeground) &&
          (b.mask[i] & shoebox_mask::kValid))
        scale[k] += static_cast<double>(b.data[i]) -
                    static_cast<double>(b.background[i]);
    scale[k] /= profile_sum[k];
  }

  std::vector<double> a_inv, cov(k_n * k_n, 0.0);
  std::int32_t rounds = 0;
  std::vector<double> last_w(voxels.size(), 0.0), last_var(voxels.size(), 0.0);
  for (std::int32_t round = 0; round < std::max(iterations, 1); ++round) {
    std::vector<double> a(k_n * k_n, 0.0), r(k_n, 0.0),
        sandwich(k_n * k_n, 0.0);
    for (std::size_t j = 0; j < voxels.size(); ++j) {
      const Voxel &v = voxels[j];
      double expected = v.background;
      for (std::size_t k = 0; k < k_n; ++k)
        expected += std::max(scale[k], 0.0) * v.q[k];
      const double w = 1.0 / std::max(gain * expected, gain * g_weight_floor);
      const double var = std::max(gain * expected, gain * g_least_variance);
      last_w[j] = w;
      last_var[j] = var;
      const double residual = v.data - v.background;
      for (std::size_t k = 0; k < k_n; ++k) {
        if (v.q[k] == 0.0)
          continue;
        r[k] += v.q[k] * residual * w;
        for (std::size_t l = 0; l < k_n; ++l) {
          a[k * k_n + l] += v.q[k] * v.q[l] * w;
          sandwich[k * k_n + l] += v.q[k] * v.q[l] * w * w * var;
        }
      }
    }
    if (!invert(a, k_n, &a_inv)) {
      for (ProfileFit &f : out)
        f.why = FitFailure::degenerate;
      return out;
    }
    for (std::size_t k = 0; k < k_n; ++k) {
      double s = 0.0;
      for (std::size_t l = 0; l < k_n; ++l)
        s += a_inv[k * k_n + l] * r[l];
      scale[k] = s;
    }
    // A^-1 S A^-1, the sandwich.
    std::vector<double> t(k_n * k_n, 0.0);
    for (std::size_t i = 0; i < k_n; ++i)
      for (std::size_t j = 0; j < k_n; ++j)
        for (std::size_t m = 0; m < k_n; ++m)
          t[i * k_n + j] += a_inv[i * k_n + m] * sandwich[m * k_n + j];
    std::fill(cov.begin(), cov.end(), 0.0);
    for (std::size_t i = 0; i < k_n; ++i)
      for (std::size_t j = 0; j < k_n; ++j)
        for (std::size_t m = 0; m < k_n; ++m)
          cov[i * k_n + j] += t[i * k_n + m] * a_inv[m * k_n + j];
    rounds = round + 1;
  }

  // Each box's background error, one number under its pixels, its variance
  // the mean background over the pixels it was estimated from (as
  // fit_on_pixels): it moves the background of every voxel the box holds by
  // its share of that voxel's mean, and through the solve every member.
  std::vector<double> background_variance(k_n, 0.0);
  for (std::size_t k = 0; k < k_n; ++k) {
    const Shoebox &b = *members[k].box;
    double foreground = 0.0, background_pixels = 0.0, background_sum = 0.0;
    for (std::size_t i = 0; i < b.size(); ++i) {
      if ((b.mask[i] & shoebox_mask::kValid) == 0)
        continue;
      if (b.mask[i] & shoebox_mask::kForeground) {
        foreground += 1.0;
        background_sum += static_cast<double>(b.background[i]);
      } else if (b.mask[i] & shoebox_mask::kBackground) {
        background_pixels += 1.0;
      }
    }
    if (background_pixels > 0.0 && foreground > 0.0)
      background_variance[k] =
          gain * (background_sum / foreground) / background_pixels;
  }
  for (std::size_t m = 0; m < k_n; ++m)
    out[m].variance = cov[m * k_n + m] * profile_sum[m] * profile_sum[m];
  for (std::size_t k = 0; k < k_n; ++k) {
    if (!(background_variance[k] > 0.0))
      continue;
    // g_l = sum_v w q_l c_kv, c_kv the box's share of the voxel's background.
    std::vector<double> g(k_n, 0.0);
    for (std::size_t j = 0; j < voxels.size(); ++j) {
      const Voxel &v = voxels[j];
      if (!v.holds[k])
        continue;
      const double share = 1.0 / std::max(v.n_boxes, 1.0);
      for (std::size_t l = 0; l < k_n; ++l)
        g[l] += last_w[j] * v.q[l] * share;
    }
    for (std::size_t m = 0; m < k_n; ++m) {
      double moved = 0.0;
      for (std::size_t l = 0; l < k_n; ++l)
        moved += a_inv[m * k_n + l] * g[l];
      const double carried = profile_sum[m] * moved;
      out[m].variance += background_variance[k] * carried * carried;
    }
  }

  for (std::size_t m = 0; m < k_n; ++m) {
    ProfileFit &f = out[m];
    f.intensity = scale[m] * profile_sum[m];
    f.iterations = rounds;
    f.measured = seen[m] / profile_sum[m];
    // With no signal, the background alone -- as it would be alone: its own
    // box's figure, from fit_on_pixels.
    f.variance_background =
        fit_on_pixels(*members[m].box, members[m].profile, gain, iterations)
            .variance_background;
    // The profile against what is left for it once the others' fitted share
    // is taken off, over its own measured foreground.
    double n = 0.0, sp = 0.0, sd = 0.0, spp = 0.0, sdd = 0.0, spd = 0.0;
    const Shoebox &b = *members[m].box;
    for (std::int32_t z = b.bbox[4]; z < b.bbox[5]; ++z)
      for (std::int32_t y = b.bbox[2]; y < b.bbox[3]; ++y)
        for (std::int32_t x = b.bbox[0]; x < b.bbox[1]; ++x) {
          const std::size_t i =
              b.at(x - b.bbox[0], y - b.bbox[2], z - b.bbox[4]);
          if ((b.mask[i] & shoebox_mask::kForeground) == 0 ||
              (b.mask[i] & shoebox_mask::kValid) == 0)
            continue;
          const Voxel &v = voxels[index.at({z, y, x})];
          double rest = v.data - v.background;
          for (std::size_t l = 0; l < k_n; ++l)
            if (l != m)
              rest -= scale[l] * v.q[l];
          const double p = v.q[m];
          n += 1.0;
          sp += p;
          sd += rest;
          spp += p * p;
          sdd += rest * rest;
          spd += p * rest;
        }
    if (n > 1.0) {
      const double c = spd / n - (sp / n) * (sd / n);
      const double va = spp / n - (sp / n) * (sp / n);
      const double vb = sdd / n - (sd / n) * (sd / n);
      if (va > 0.0 && vb > 0.0)
        f.correlation = c / std::sqrt(va * vb);
    }
    // The neighbours' counts in its summed foreground, and what taking them
    // off adds to the sum's variance: c' Cov c - 2 c' A^-1 h, h_l the sum
    // over its foreground of w var q_l -- the covariance of the counts summed
    // with the scales fitted from them.
    std::vector<double> cm(k_n, 0.0), hm(k_n, 0.0);
    for (std::int32_t z = b.bbox[4]; z < b.bbox[5]; ++z)
      for (std::int32_t y = b.bbox[2]; y < b.bbox[3]; ++y)
        for (std::int32_t x = b.bbox[0]; x < b.bbox[1]; ++x) {
          const std::size_t i =
              b.at(x - b.bbox[0], y - b.bbox[2], z - b.bbox[4]);
          if ((b.mask[i] & shoebox_mask::kForeground) == 0 ||
              (b.mask[i] & shoebox_mask::kValid) == 0)
            continue;
          const std::size_t j = index.at({z, y, x});
          for (std::size_t l = 0; l < k_n; ++l) {
            if (l != m)
              cm[l] += voxels[j].q[l];
            hm[l] += last_w[j] * last_var[j] * voxels[j].q[l];
          }
        }
    double shares = 0.0, quadratic = 0.0, cross = 0.0;
    for (std::size_t l = 0; l < k_n; ++l) {
      shares += scale[l] * cm[l];
      for (std::size_t q = 0; q < k_n; ++q) {
        quadratic += cm[l] * cov[l * k_n + q] * cm[q];
        cross += cm[l] * a_inv[l * k_n + q] * hm[q];
      }
    }
    f.neighbours = shares;
    f.neighbours_variance = quadratic - 2.0 * cross;
    f.valid = true;
  }
  return out;
}

} // namespace mxi

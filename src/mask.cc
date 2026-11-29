#include "mask.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace mxi {

namespace {

// Where a ray offset from s1 by (t1, t2) radians in the frame's own plane
// lands on the panel, in pixels. The offsets are small -- three sigma is a
// hundredth of a degree here -- so moving along the tangent plane and
// renormalising is accurate well past the pixel it is used to find.
bool offset_pixel(const Panel &p, const KabschFrame &frame, double t1,
                  double t2, double *px_fast, double *px_slow) {
  const double length = frame.s1.norm();
  if (!(length > 0.0))
    return false;
  Vec3 s = frame.s1 + (frame.e1 * t1 + frame.e2 * t2) * length;
  const double n = s.norm();
  if (!(n > 0.0))
    return false;
  s = s * (length / n);
  const auto hit = p.intersect(s);
  if (!hit.has_value())
    return false;
  *px_fast = hit->first;
  *px_slow = hit->second;
  return true;
}

} // namespace

const char *describe(BoxRejection why) {
  switch (why) {
  case BoxRejection::kNone:
    return "kept";
  case BoxRejection::kNoPanel:
    return "no such panel";
  case BoxRejection::kNoFrame:
    return "no Kabsch frame";
  case BoxRejection::kSmallZeta:
    return "zeta below the cut";
  case BoxRejection::kNoIntersection:
    return "a corner misses the detector";
  case BoxRejection::kTooManyImages:
    return "spans too many images";
  case BoxRejection::kOffDetector:
    return "off the detector or the scan";
  }
  return "unknown";
}

bool integration_bbox(const Experiment &e, const Prediction &p,
                      const MaskOptions &options, std::int32_t bbox[6],
                      BoxRejection *why) {
  const auto refuse = [&](BoxRejection reason) {
    if (why != nullptr)
      *why = reason;
    return false;
  };
  if (why != nullptr)
    *why = BoxRejection::kNone;
  if (p.panel >= e.detector.size())
    return refuse(BoxRejection::kNoPanel);
  const Panel &panel = e.detector[p.panel];
  const Vec3 s1 = p.s1;
  const KabschFrame frame = kabsch_frame(e, s1);
  if (!frame.valid)
    return refuse(BoxRejection::kNoFrame);
  if (std::fabs(frame.zeta) < options.min_zeta) {
    return refuse(BoxRejection::kSmallZeta);
  }

  // The BOX is wider than the foreground region, to hold background. The mask
  // below still marks only the n_sigma region as foreground.
  const double scale = options.box_scale > 1.0 ? options.box_scale : 1.0;
  const double t = Scan::radians(options.n_sigma * options.sigma_d) * scale;
  if (!(t > 0.0))
    return refuse(BoxRejection::kNoFrame);

  // The four corners of the region in the tangent plane. The mapping is
  // smooth and monotonic over an offset this small, so the corners bound it.
  double low_fast = 0.0, high_fast = 0.0, low_slow = 0.0, high_slow = 0.0;
  bool first = true;
  for (std::int32_t i = 0; i < 4; ++i) {
    const double t1 = (i & 1) ? t : -t;
    const double t2 = (i & 2) ? t : -t;
    double px_fast = 0.0, px_slow = 0.0;
    if (!offset_pixel(panel, frame, t1, t2, &px_fast, &px_slow)) {
      return refuse(BoxRejection::kNoIntersection);
    }
    if (first) {
      low_fast = high_fast = px_fast;
      low_slow = high_slow = px_slow;
      first = false;
    } else {
      low_fast = std::fmin(low_fast, px_fast);
      high_fast = std::fmax(high_fast, px_fast);
      low_slow = std::fmin(low_slow, px_slow);
      high_slow = std::fmax(high_slow, px_slow);
    }
  }

  // The rotation half-width, which is sigma_M divided by zeta: a reflection
  // crossing the sphere obliquely takes longer to do it.
  // In the rotation direction the box follows the foreground: DIALS' image
  // extents agree with ours already, 99.3 per cent of the time, so widening
  // here would break what is right to fix what is not.
  const double half = Scan::radians(options.n_sigma * options.sigma_m) /
                      std::fabs(frame.e3_zeta);
  const double z_low = e.scan.z_from_phi(p.phi - half);
  const double z_high = e.scan.z_from_phi(p.phi + half);

  bbox[0] = static_cast<std::int32_t>(std::floor(low_fast));
  bbox[1] = static_cast<std::int32_t>(std::ceil(high_fast));
  bbox[2] = static_cast<std::int32_t>(std::floor(low_slow));
  bbox[3] = static_cast<std::int32_t>(std::ceil(high_slow));
  bbox[4] = static_cast<std::int32_t>(std::floor(std::fmin(z_low, z_high)));
  bbox[5] = static_cast<std::int32_t>(std::ceil(std::fmax(z_low, z_high)));

  if (bbox[5] - bbox[4] > options.max_images) {
    return refuse(BoxRejection::kTooManyImages);
  }

  // Clipped to what exists. A box hanging off the edge of the detector or the
  // end of the scan is kept, cut down to the part that is real.
  bbox[0] = std::max<std::int32_t>(bbox[0], 0);
  bbox[2] = std::max<std::int32_t>(bbox[2], 0);
  bbox[1] = std::min<std::int32_t>(
      bbox[1], static_cast<std::int32_t>(panel.image_size[0]));
  bbox[3] = std::min<std::int32_t>(
      bbox[3], static_cast<std::int32_t>(panel.image_size[1]));
  // The scan's own frames, which begin at its first image's array index.
  bbox[4] = std::max<std::int32_t>(bbox[4],
                                   static_cast<std::int32_t>(e.scan.z_first()));
  bbox[5] = std::min<std::int32_t>(bbox[5],
                                   static_cast<std::int32_t>(e.scan.z_last()));
  if (!(bbox[1] > bbox[0] && bbox[3] > bbox[2] && bbox[5] > bbox[4])) {
    return refuse(BoxRejection::kOffDetector);
  }
  return true;
}

namespace {

// Which voxels of the box `bbox` lie inside reflection p's foreground region,
// under the experiment's models and the options' profile model: one byte a
// voxel, z slowest, then y, then x. For p's own box -- its mask -- or another
// reflection's, where p is the neighbour whose foreground lies over it.
void region_of(const Experiment &e, const Prediction &p,
               const MaskOptions &options, const std::int32_t bbox[6],
               std::vector<std::uint8_t> *inside) {
  const Panel &panel = e.detector[p.panel];
  const KabschFrame frame = kabsch_frame(e, p.s1);
  const std::int32_t nx = bbox[1] - bbox[0], ny = bbox[3] - bbox[2],
                     nz = bbox[5] - bbox[4];
  inside->assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                     static_cast<std::size_t>(nz),
                 0);
  if (nx <= 0 || ny <= 0 || nz <= 0)
    return;
  const double width = Scan::radians(e.scan.osc_width);

  // eps1 and eps2 depend only on where a pixel is on the detector, and eps3
  // only on which image it is. Computing all three per voxel evaluates the
  // detector mapping nz times over for every pixel -- and that mapping has a
  // parallax correction with an exp() in it. On a thirty degree sweep this
  // loop was 63 per cent of the whole integration, more than reading and
  // decompressing the images put together.
  //
  // So the face is computed once and the images once: nx*ny + nz evaluations
  // instead of nx*ny*nz. The arithmetic is unchanged and so is every mask.
  const std::int32_t face = nx * ny;
  std::vector<double> eps1(static_cast<std::size_t>(face));
  std::vector<double> eps2(static_cast<std::size_t>(face));
  // Each pixel's place in mm from the panel's table, computed once; a pixel
  // off the panel (a box over its edge) as before.
  const std::vector<std::pair<double, double>> &table = pixel_mm_table(panel);
  const std::int64_t panel_w = panel.image_size[0],
                     panel_h = panel.image_size[1];
  for (std::int32_t y = 0; y < ny; ++y) {
    for (std::int32_t x = 0; x < nx; ++x) {
      const std::int64_t px = bbox[0] + x, py = bbox[2] + y;
      const bool on = px >= 0 && px < panel_w && py >= 0 && py < panel_h;
      const Epsilon eps =
          on ? epsilon_at_mm(
                   frame, panel,
                   table[static_cast<std::size_t>(py * panel_w + px)].first,
                   table[static_cast<std::size_t>(py * panel_w + px)].second,
                   p.phi, p.phi)
             : epsilon_of(e, frame, panel, static_cast<double>(px) + 0.5,
                          static_cast<double>(py) + 0.5, p.phi, p.phi);
      const std::size_t at =
          static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
          static_cast<std::size_t>(x);
      eps1[at] = eps.e1;
      eps2[at] = eps.e2;
    }
  }
  std::vector<double> eps3(static_cast<std::size_t>(nz));
  for (std::int32_t z = 0; z < nz; ++z) {
    const double image = static_cast<double>(bbox[4] + z) + 0.5;
    const double phi = Scan::radians(e.scan.osc_start) +
                       (image - static_cast<double>(e.scan.z_offset)) * width;
    eps3[static_cast<std::size_t>(z)] =
        Scan::degrees(frame.e3_zeta * (phi - p.phi));
  }

  if (options.shape == RegionShape::kDials) {
    // DIALS's rule: eps1, eps2 at the pixel CORNERS, a pixel foreground when
    // the nearest is within n sigma_D, the same on every image of the box.
    const std::int32_t cx = nx + 1, cy = ny + 1;
    std::vector<double> r2(static_cast<std::size_t>(cx) *
                           static_cast<std::size_t>(cy));
    const double limit = options.n_sigma * options.sigma_d;
    for (std::int32_t y = 0; y < cy; ++y)
      for (std::int32_t x = 0; x < cx; ++x) {
        const Epsilon c =
            epsilon_of(e, frame, panel, static_cast<double>(bbox[0] + x),
                       static_cast<double>(bbox[2] + y), p.phi, p.phi);
        r2[static_cast<std::size_t>(y) * static_cast<std::size_t>(cx) +
           static_cast<std::size_t>(x)] =
            (c.e1 * c.e1 + c.e2 * c.e2) / (limit * limit);
      }
    std::vector<std::uint8_t> face_in(static_cast<std::size_t>(face));
    for (std::int32_t y = 0; y < ny; ++y)
      for (std::int32_t x = 0; x < nx; ++x) {
        const std::size_t a =
            static_cast<std::size_t>(y) * static_cast<std::size_t>(cx) +
            static_cast<std::size_t>(x);
        const double nearest =
            std::min(std::min(r2[a], r2[a + 1]),
                     std::min(r2[a + static_cast<std::size_t>(cx)],
                              r2[a + static_cast<std::size_t>(cx) + 1]));
        face_in[static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
                static_cast<std::size_t>(x)] = nearest <= 1.0 ? 1 : 0;
      }
    for (std::int32_t z = 0; z < nz; ++z)
      std::copy(face_in.begin(), face_in.end(),
                inside->begin() + static_cast<std::ptrdiff_t>(z) * face);
    return;
  }
  std::size_t at = 0;
  for (std::int32_t z = 0; z < nz; ++z) {
    for (std::int32_t y = 0; y < ny; ++y) {
      for (std::int32_t x = 0; x < nx; ++x, ++at) {
        const std::size_t on_face =
            static_cast<std::size_t>(y) * static_cast<std::size_t>(nx) +
            static_cast<std::size_t>(x);
        // In sigmas, which is the only scale on which the three directions
        // are comparable: eps1 and eps2 are measured against sigma_D and eps3
        // against sigma_M, and here they differ by a factor of four.
        const double u1 = eps1[on_face] / options.sigma_d;
        const double u2 = eps2[on_face] / options.sigma_d;
        const double u3 = eps3[static_cast<std::size_t>(z)] / options.sigma_m;
        const bool in = options.shape == RegionShape::kEllipsoid
                            ? (u1 * u1 + u2 * u2 + u3 * u3) <=
                                  options.n_sigma * options.n_sigma
                            : (std::fabs(u1) <= options.n_sigma &&
                               std::fabs(u2) <= options.n_sigma &&
                               std::fabs(u3) <= options.n_sigma);
        (*inside)[at] = in ? 1 : 0;
      }
    }
  }
}

} // namespace

bool build_shoebox(const Experiment &e, const Prediction &p,
                   const MaskOptions &options, Shoebox *box, BoxRejection *why,
                   bool zero_pixels) {
  if (box == nullptr)
    return false;
  std::int32_t bbox[6];
  if (!integration_bbox(e, p, options, bbox, why))
    return false;

  box->panel = static_cast<std::int32_t>(p.panel);
  for (std::int32_t i = 0; i < 6; ++i)
    box->bbox[i] = bbox[i];
  box->flag = 2;
  const std::size_t n = box->size();
  if (zero_pixels)
    box->data.assign(n, 0.0f);
  else
    box->data.resize(n); // the caller writes every voxel
  box->background.assign(n, 0.0f);
  box->mask.assign(n, 0);

  // Every voxel is valid -- nothing here has read an image, so nothing is
  // known to be bad -- and each is either in the region or around it.
  std::vector<std::uint8_t> inside;
  region_of(e, p, options, bbox, &inside);
  for (std::size_t i = 0; i < n; ++i)
    box->mask[i] = static_cast<std::uint8_t>(
        shoebox_mask::kValid |
        (inside[i] ? shoebox_mask::kForeground : shoebox_mask::kBackground));
  return true;
}

void mark_overlapped(const Experiment &e, const Prediction &q,
                     const MaskOptions &options, const std::int32_t q_bbox[6],
                     Shoebox *box) {
  if (box == nullptr || box->mask.size() != box->size() ||
      q.panel != static_cast<std::size_t>(box->panel))
    return;
  // Only where the two boxes meet: q's foreground lies inside its own box.
  std::int32_t meet[6];
  for (std::int32_t k = 0; k < 6; k += 2) {
    meet[k] = std::max(box->bbox[k], q_bbox[k]);
    meet[k + 1] = std::min(box->bbox[k + 1], q_bbox[k + 1]);
    if (meet[k] >= meet[k + 1])
      return;
  }
  std::vector<std::uint8_t> inside;
  region_of(e, q, options, meet, &inside);
  std::size_t at = 0;
  for (std::int32_t z = meet[4]; z < meet[5]; ++z)
    for (std::int32_t y = meet[2]; y < meet[3]; ++y)
      for (std::int32_t x = meet[0]; x < meet[1]; ++x, ++at)
        if (inside[at])
          box->mask[box->at(x - box->bbox[0], y - box->bbox[2],
                            z - box->bbox[4])] |= shoebox_mask::kOverlapped;
}

bool foregrounds_meet(const Experiment &ea, const Prediction &a,
                      const MaskOptions &oa, const std::int32_t a_bbox[6],
                      const Experiment &eb, const Prediction &b,
                      const MaskOptions &ob, const std::int32_t b_bbox[6]) {
  if (a.panel != b.panel)
    return false;
  std::int32_t meet[6];
  for (std::int32_t k = 0; k < 6; k += 2) {
    meet[k] = std::max(a_bbox[k], b_bbox[k]);
    meet[k + 1] = std::min(a_bbox[k + 1], b_bbox[k + 1]);
    if (meet[k] >= meet[k + 1])
      return false;
  }
  std::vector<std::uint8_t> in_a, in_b;
  region_of(ea, a, oa, meet, &in_a);
  region_of(eb, b, ob, meet, &in_b);
  for (std::size_t i = 0; i < in_a.size() && i < in_b.size(); ++i)
    if (in_a[i] && in_b[i])
      return true;
  return false;
}

} // namespace mxi

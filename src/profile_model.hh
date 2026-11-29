// The Gaussian profile model: sigma_D, the beam divergence, and sigma_M, the
// reflecting range. Kabsch (2010a), Acta Cryst. D66, 133-144, section 3.1.
//
// These two numbers fix the integration region. The reflection mask is
//
//     |eps1| <= delta_D / 2,  |eps2| <= delta_D / 2,  |eps3| <= delta_M / 2
//
// in the per-reflection frame of section 2.3, with delta_D and delta_M taken
// as six to ten times sigma_D and sigma_M. Get them wrong and every shoebox is
// the wrong size, which costs intensity if too small and background if too
// large.
//
// THE PIXEL TO MILLIMETRE CONVENTION
// ----------------------------------
// Every pixel here is mapped through `Panel::px_to_mm`, parallax and all,
// because that is the mapping the `s1` it is compared against was built with.
// Mixing the two -- a plain multiplication by the pixel size on one side and a
// corrected one on the other -- displaces every pixel radially by about half a
// pixel. That is not visible in a width, which is why it survived: it showed
// up only when the centroid of each spot was compared with its prediction in
// the frame, as a systematic offset of 0.44 sigma in eps2 and nothing at all
// in eps1 or eps3. With the conventions matched the offset is zero to a
// millionth of a degree.
//
// The cost is that sigma_D moves from 0.0308 to 0.0274 degrees, further from
// dials.integrate rather than closer. That is recorded rather than tuned away:
// a mapping that is demonstrably inconsistent cannot be the right one however
// well its number agrees.
//
// STATUS
// ------
// `beam_divergence` implements Kabsch's estimator and is verified against
// synthetic spots whose angular spread is known in advance. On real insulin it
// gives 0.0274 degrees where dials.integrate records 0.0317. That difference
// is NOT explained -- see docs/integration.md. Do not treat the two as
// interchangeable until it is.

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "geometry.hh"
#include "shoebox.hh"

namespace mxi {

struct ProfileModel {
  //: Standard deviation of the beam divergence, in degrees.
  double sigma_d = 0.0;
  //: Standard deviation of the reflecting range, in degrees.
  double sigma_m = 0.0;
  //: How many standard deviations the integration region spans.
  double n_sigma = 3.0;
  //: Reflections that contributed.
  std::size_t n_used = 0;
};

//: One reflection's contribution: the variance of the angles between its
//: pixels' diffracted-beam directions and its own diffracted beam, weighted by
//: the counts.
//:
//: Returns false if the box carries too little signal to have a variance --
//: one count cannot have a spread, and dividing by zero to say so would put a
//: NaN into the mean and lose every other reflection with it.
bool spot_angular_variance(const Experiment &e, const Shoebox &box,
                           const Vec3 &s1, double *variance);

//: One contribution to the reflecting-range estimate: a reflection seen on one
//: image, the angular gap between its Bragg maximum and that image's centre,
//: and its zeta.
//:
//: One per IMAGE, not one per reflection. With one per reflection the gap is
//: bounded by half an oscillation width by construction, the likelihood is
//: maximised by driving sigma to zero, and the estimate is meaningless. A
//: mosaic crystal puts a spot on images well away from its Bragg angle, and
//: that spread is the entire signal.
struct RangeSample {
  //: Radians between the Bragg maximum and the centre of the image.
  double delta = 0.0;
  //: |m2 . e1|, which corrects for the path length through the Ewald sphere.
  double zeta = 0.0;
  //: The image's foreground counts, less the box's background: its weight in
  //: the counts-weighted ("extended") likelihood. The basic one ignores it.
  double counts = 0.0;
};

//: The fraction of a reflection's intensity recorded on an image whose centre
//: is `delta` away, for a reflecting range of `sigma` and the given zeta.
//: Kabsch section 2.4, as a density in delta.
double recorded_fraction(double delta, double zeta, double sigma,
                         double oscillation);

//: Gather one sample per image a reflection was seen on, from the frames of
//: its shoebox that carry foreground counts.
std::vector<RangeSample> range_samples(const Experiment &e, const Shoebox &box,
                                       double phi_calculated, double zeta);

//: zeta = m2 . e1, with e1 the axis a reciprocal lattice point would cross the
//: Ewald sphere about by the shortest route.
//:
//: e1 is the CROSS product of the diffracted and incident beams, s1 x s0,
//: normalised -- perpendicular to both, as Kabsch section 2.3 defines it after
//: Schutt & Winkler. Using the difference s1 - s0 instead, which is the
//: reciprocal lattice vector and points somewhere else entirely, put sigma_M
//: out by fifty per cent.
double compute_zeta(const Experiment &e, const Vec3 &s1);

//: sigma_M by maximum likelihood over those samples. Kabsch section 3.1.
//:
//: Samples with |zeta| below `min_zeta` are dropped: their reflecting range is
//: sigma_M / |zeta|, which diverges, and they carry no information about
//: sigma_M while dominating the likelihood.
//:
//: `weighted`: each sample's log-likelihood weighted by its image's counts,
//: as dials's `extended` estimator, rather than each image with foreground
//: counting once (`basic`, both programs' default). Counted once, the estimate
//: measures how far a spot's foreground spans, which grows with its
//: brightness: on NE-CAT insulin 0.040 degrees for the weakest sixth to 0.179
//: for the strongest, 0.125 overall, where second moments of the same spots
//: give 0.083 and DIALS 0.089 (mxsim's note, outstanding item 63).
double reflecting_range(const std::vector<RangeSample> &samples,
                        double oscillation, double min_zeta = 0.05,
                        bool weighted = false);

//: The width of a spot in rotation angle as two parts (Graeme, 29 November):
//: the crystal's, sigma_c / |zeta| as Kabsch has it, with sigma_c free in each
//: of `bins` resolution bins -- Nave's mosaic blocks make it grow at low
//: resolution -- and w0, fixed in rotation angle whatever zeta, which a
//: single sigma_M cannot hold: phi width^2 = (sigma_c(d) / |zeta|)^2 + w0^2.
//: Fitted by the same likelihood as reflecting_range, by coordinate descent,
//: golden section in each parameter in turn, from the bins' own sigma_M and
//: w0 zero. Radians; nll_* the negative log-likelihoods with w0 zero and as
//: fitted.
struct JointWidthFit {
  std::vector<double> sigma_c;
  double w0 = 0.0;
  double nll_without = 0.0, nll_with = 0.0;
  std::int32_t rounds = 0;
};
JointWidthFit fit_joint_width(const std::vector<RangeSample> &samples,
                              const std::vector<std::size_t> &bin,
                              std::size_t bins, double oscillation,
                              bool weighted);

//: The two-part rotation width for integration (mxi integrate
//: --rotation-width two-part): fit_joint_width, counts-weighted, over `bins`
//: quantile bins of the samples' resolutions, each bin's crystal width put
//: at its median resolution. sample_d is each sample's spot's resolution;
//: degrees in and out. False, and `out` left as it was, with too few
//: samples to fit.
bool fit_rotation_width(const std::vector<RangeSample> &samples,
                        const std::vector<double> &sample_d,
                        double osc_width_deg, double sigma_ref_deg,
                        RotationWidth *out, std::size_t bins = 8);

// --------------------------------------------------------------------------
// Widths measured from integrated shoeboxes (mxi profile --measured)
// --------------------------------------------------------------------------
//
// Graeme, 29 November: the widths above come from spot finding's pixels, cut
// at its threshold, so weak spots -- mostly at high resolution -- look
// narrower than they are; and integration's boxes cut the strong spots' tails
// too (a tenth of the strongest overrun theirs at three sigma). So: from an
// integration with wide boxes, every image of each box, its foreground's
// counts less background summed with their sign, and the likelihood
// conditioned on the box -- each image's share of the model over the share
// inside the box -- so that what the box cut is not counted as absent.

//: One reflection's profile in rotation from its integrated shoebox.
struct BoxProfile {
  double zeta = 0.0;
  std::vector<double> lo, hi; //: each image's phi range less phi_c, radians
  std::vector<double> counts; //: its foreground less background, signed
  double total = 0.0;
};

//: False if any foreground pixel is invalid -- a gap would shape the profile
//: -- or the box has no foreground.
bool box_profile(const Experiment &e, const Shoebox &box, double phi_c,
                 double zeta, BoxProfile *out);

//: Its negative log-likelihood for a width in phi of `width` radians, a
//: Gaussian truncated to the box: -sum c_z log(P_z / F), P_z the image's share,
//: F the box's. Shares floored, so that one noisy tail image, its counts
//: negative and its share near nothing, cannot decide the answer.
double box_profile_nll(const BoxProfile &p, double width);

//: The joint fit of fit_joint_width over box profiles: the width in phi
//: sqrt((sigma_c(bin) / |zeta|)^2 + w0^2). Radians.
JointWidthFit fit_measured_width(const std::vector<BoxProfile> &profiles,
                                 const std::vector<std::size_t> &bin,
                                 std::size_t bins);

//: One factor on every profile's crystal width, as fit_width_factor.
double fit_measured_factor(const std::vector<BoxProfile> &profiles,
                           const std::vector<double> &sigma_c, double w0);

//: The tails: the counts on images whose centres lie beyond 3 and 4 widths
//: of the prediction, as a fraction of all the counts, observed and as the
//: Gaussian truncated to the same boxes has it. Over a set, counts-weighted.
struct TailFractions {
  double observed3 = 0.0, model3 = 0.0, observed4 = 0.0, model4 = 0.0;
  double truncated = 0.0; //: share of profiles whose box holds under 0.99
};
TailFractions tail_fractions(const std::vector<BoxProfile> &profiles,
                             const std::vector<double> &width);

//: One factor f on every sample's crystal width, the rest held: phi width^2 =
//: (f sigma_c / |zeta|)^2 + w0^2. Near one in every bin of 1/|zeta| where the
//: model holds; falling with 1/|zeta| where part of the width does not scale
//: as Kabsch's model says.
double fit_width_factor(const std::vector<RangeSample> &samples,
                        const std::vector<double> &sigma_c, double w0,
                        double oscillation, bool weighted);

// --------------------------------------------------------------------------
// The per-reflection frame, and what fraction of a spot it captures
// --------------------------------------------------------------------------

//: Kabsch section 2.3. The frame in which every reflection looks the same,
//: whatever its path through the Ewald sphere and however obliquely it struck
//: the detector.
//:
//:     e1 = s1 x s0,  normalised    the axis of the shortest crossing
//:     e2 = s1 x e1,  normalised
//:     e3 = s1 + s0,  normalised
struct KabschFrame {
  bool valid = false;
  Vec3 e1, e2, e3;
  Vec3 s1;
  double zeta = 0.0;
  //: What eps3 is formed with, eps3 = e3_zeta (phi - phi_c): zeta itself,
  //: or with the experiment's two-part rotation width zeta sigma_ref /
  //: sigma_eff, which puts the reflection's width into units of the single
  //: sigma_M every grid, mask and box is built in (RotationWidth, geometry.hh).
  //: zeta stays the geometry's -- the Lorentz factor, the min-zeta cut, the
  //: zeta column.
  double e3_zeta = 0.0;
};
KabschFrame kabsch_frame(const Experiment &e, const Vec3 &s1);

//: Where a pixel sits in that frame, in DEGREES, as Kabsch writes it.
//:
//: eps1 and eps2 are the angular offsets on the Ewald sphere, so they are
//: compared against sigma_D; eps3 is the rotation offset scaled by zeta, and
//: is compared against sigma_M.
struct Epsilon {
  double e1 = 0.0, e2 = 0.0, e3 = 0.0;
};
//: Every pixel centre's place on a panel in mm, as px_to_mm gives it at
//: (x + 0.5, y + 0.5): computed once a panel geometry, parallax and all, and
//: shared. region_of had computed it again for every box a pixel is in --
//: building shoeboxes, most of opening them on crowded data (ferritin). Row
//: by row, image_size[0] to a row.
const std::vector<std::pair<double, double>> &pixel_mm_table(const Panel &p);

//: epsilon_of from a pixel's place in mm: the same arithmetic, which
//: epsilon_of now calls, so that the two cannot differ.
Epsilon epsilon_at_mm(const KabschFrame &frame, const Panel &p, double mm_fast,
                      double mm_slow, double phi_image, double phi_calculated);

Epsilon epsilon_of(const Experiment &e, const KabschFrame &frame,
                   const Panel &p, double px_fast, double px_slow,
                   double phi_image, double phi_calculated);

//: What fraction of a spot's counts lie within `n` sigma, for n = 1 .. 4.
//:
//: The test this exists for: a Gaussian taken to three sigma holds essentially
//: all of its density. If one sigma already holds it, the sigmas are too
//: large; if three sigma holds only part of it, they are too small. It
//: measures the model against the data, and needs no agreement with anyone.
struct Capture {
  //: Fraction of counts inside n sigma in every direction at once, indexed 0
  //: to 3 for n = 1 to 4.
  double fraction[4] = {0.0, 0.0, 0.0, 0.0};
  //: The two directions separately, which is what says WHICH sigma is wrong.
  //: `detector` cuts on eps1 and eps2 against sigma_D and ignores eps3;
  //: `rotation` cuts on eps3 against sigma_M and ignores the other two.
  double detector[4] = {0.0, 0.0, 0.0, 0.0};
  double rotation[4] = {0.0, 0.0, 0.0, 0.0};
  //: Counts inside the shoebox at all. The boxes a spot finder writes are
  //: small, so at three or four sigma the box truncates the spot before the
  //: model does, and a fraction near one may mean the box ran out rather than
  //: the model succeeded. Reported so that cannot be mistaken.
  double counts = 0.0;
  std::size_t n_spots = 0;
};
Capture capture_fractions(const Experiment &e,
                          const std::vector<Shoebox> &boxes,
                          const std::vector<Vec3> &s1,
                          const std::vector<double> &phi_calculated,
                          double sigma_d, double sigma_m);

//: sigma_D as the root mean of those variances, over the reflections given.
//:
//: Kabsch section 3.1: "determine the centroid and variance s^2 of the
//: intensity-weighted diffracted-beam directions", then
//: sigma_D^2 = (1/n) sum s_j^2.
double beam_divergence(const Experiment &e, const std::vector<Shoebox> &boxes,
                       const std::vector<Vec3> &s1, std::size_t *n_used);

} // namespace mxi

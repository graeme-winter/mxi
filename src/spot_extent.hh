// The rotation profile modelled from the indexed spots, their extents censored
// by spot finding's threshold (Graeme, 29 November).
//
// Spot finding keeps a pixel when its count is at least b + 3 sqrt(b), b its
// local background, and with --subtract-background writes b beside every
// signal pixel (shoebox_background): on insulin no signal pixel of 507,309
// fell below its own b + 3 sqrt(b), the faintest 1 per cent at 3.08. So a
// strong spot is a censored observation: on each image of its extent its
// brightest pixel, above threshold, and on the images either side nothing
// that reached it. A model of the rotation profile predicts both -- the peaks
// within and where the spot crosses the threshold -- and is fitted to both;
// predicting each spot's full extent is then its test, the question mxeq
// capture asks of integration's boxes, asked before integration.
//
// The profile in rotation angle: a Gaussian core of width
//
//     s = sqrt((sigma_c(d) / |zeta|)^2 + w0^2),
//     sigma_c(d)^2 = eta^2 + (k tan theta)^2,
//
// w0 fixed in rotation angle (one image's worth on three crystals), eta the
// crystal's angular spread and k tan theta a spread growing with resolution
// as wavelength spread or cell variation gives one; and a heavy tail, a
// fraction f of the spot r times as wide -- about 2 per cent of the counts lie
// beyond 3 widths on insulin and on Graeme's crystal, a Gaussian's 0.3.
// Degrees throughout the model; radians where the geometry wants them.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace mxi {

struct RotationProfileModel {
  double w0 = 0.0;  //: fixed in rotation angle, degrees
  double eta = 0.1; //: the crystal's angular spread, degrees
  double k = 0.0;   //: degrees per unit tan theta
  double f = 0.0;   //: the tail's share of the spot
  double r = 3.0;   //: the tail's width over the core's
  //: The tail's centre less the core's, in core widths: negative, early.
  //: Insulin's spots begin before a symmetric model's prediction often and
  //: end after it hardly ever -- an early tail, as capture showed (twelve
  //: early overruns to one late) -- which a symmetric tail fixes on one side
  //: by inventing one on the other.
  double shift = 0.0;
  //: The core's width in rotation angle, degrees.
  double core(double zeta, double tan_theta) const;
  //: The share of the spot on an image spanning [lo, hi) degrees of rotation
  //: from its prediction.
  double share(double lo, double hi, double zeta, double tan_theta) const;
};

//: One indexed spot in rotation, from its strong shoebox.
struct SpotRotation {
  double zeta = 0.0, tan_theta = 0.0, d = 0.0;
  std::int32_t z0 = 0, z1 = 0;    //: its extent, images [z0, z1), absolute
  std::vector<double> lo, hi;     //: each image's rotation range less the
                                  //: prediction, degrees: z0 - 1 to z1
  std::vector<double> peak;       //: the brightest pixel's count: z0 to z1 - 1
                                  //: (-1 where the image holds none of it)
  std::vector<double> background; //: that pixel's b
  double edge_background = 0.0;   //: b for the images either side
  double excess = 0.0;            //: sum of the peaks less their backgrounds
};

//: The spot's amplitude for a model: its peaks' excess over the model's
//: share within the extent -- closed form, the bulk not the edges.
double spot_amplitude(const SpotRotation &s, const RotationProfileModel &m);

//: Its negative log-likelihood: Poisson for the peaks within the extent,
//: and for each image either side the Poisson probability that the
//: brightest pixel stayed below b + 3 sqrt(b).
double spot_nll(const SpotRotation &s, const RotationProfileModel &m);

//: The images the model puts above threshold: where b + A share reaches
//: b + 3 sqrt(b), A the spot's amplitude -- the first and one past the last,
//: absolute; searched up to `reach` images either side of the observed.
struct PredictedExtent {
  std::int32_t z0 = 0, z1 = 0;
};
PredictedExtent predict_extent(const SpotRotation &s,
                               const RotationProfileModel &m,
                               double oscillation_deg, std::int32_t reach = 40);

//: The fit over all the spots: coordinate descent, golden section in each
//: parameter in turn. `free` says which are fitted -- the single Gaussian of
//: today is eta alone.
struct ExtentFit {
  RotationProfileModel model;
  double nll = 0.0;
  std::int32_t rounds = 0;
};
struct FreeParameters {
  bool w0 = true, eta = true, k = true, tail = true, shift = true;
};
ExtentFit fit_extent_model(const std::vector<SpotRotation> &spots,
                           RotationProfileModel start, FreeParameters free);

} // namespace mxi

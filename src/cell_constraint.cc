#include "cell_constraint.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mxi {

namespace {

Mat3 zero() { return {0, 0, 0, 0, 0, 0, 0, 0, 0}; }

Mat3 add(const Mat3 &a, const Mat3 &b) {
  Mat3 r;
  for (std::size_t k = 0; k < 9; ++k)
    r.m[k] = a.m[k] + b.m[k];
  return r;
}

double inner(const Mat3 &a, const Mat3 &b) {
  double s = 0.0;
  for (std::size_t k = 0; k < 9; ++k)
    s += a.m[k] * b.m[k];
  return s;
}

double largest(const Mat3 &a) {
  double s = 0.0;
  for (double v : a.m)
    s = std::fmax(s, std::abs(v));
  return s;
}

// The cross-product matrix of the unit vector along axis k: d/dt of a
// rotation by t about it, at t = 0.
Mat3 generator(std::size_t k) {
  switch (k) {
  case 0:
    return {0, 0, 0, 0, 0, -1, 0, 1, 0};
  case 1:
    return {0, 0, 1, 0, 0, 0, -1, 0, 0};
  default:
    return {0, -1, 0, 1, 0, 0, 0, 0, 0};
  }
}

} // namespace

Mat3 upper_cholesky(const Mat3 &g) {
  const double r00 = std::sqrt(g(0, 0));
  const double r01 = g(0, 1) / r00, r02 = g(0, 2) / r00;
  const double r11 = std::sqrt(g(1, 1) - r01 * r01);
  const double r12 = (g(1, 2) - r01 * r02) / r11;
  const double r22 = std::sqrt(g(2, 2) - r02 * r02 - r12 * r12);
  if (!(r00 > 0.0) || !(r11 > 0.0) || !(r22 > 0.0))
    throw std::runtime_error("a metric that is not positive definite");
  return {r00, r01, r02, 0.0, r11, r12, 0.0, 0.0, r22};
}

CellConstraint::CellConstraint(
    const std::vector<std::array<std::int32_t, 9>> &rotations) {
  for (const auto &r : rotations) {
    Mat3 R;
    for (std::size_t k = 0; k < 9; ++k)
      R.m[k] = static_cast<double>(r[k]);
    rotations_.push_back(R);
  }
  if (rotations_.empty())
    rotations_.push_back(Mat3::identity());
  // The group's average applied to the six unit symmetric matrices spans the
  // metrics it allows; Gram-Schmidt makes an orthonormal basis of them, in
  // the same order every time.
  const double h = 1.0 / std::sqrt(2.0);
  const Mat3 units[6] = {
      {1, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 1, 0, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0, 0, 1}, {0, h, 0, h, 0, 0, 0, 0, 0},
      {0, 0, h, 0, 0, 0, h, 0, 0}, {0, 0, 0, 0, 0, h, 0, h, 0}};
  for (const Mat3 &u : units) {
    Mat3 v = zero();
    for (const Mat3 &R : rotations_)
      v = add(v, R * u * R.transpose());
    v = v * (1.0 / static_cast<double>(rotations_.size()));
    for (const Mat3 &e : basis_)
      v = v - e * inner(v, e);
    const double n = std::sqrt(inner(v, v));
    // The averages have elements of order one, integer rotations in any
    // setting; what is left after the basis is removed is zero or of order
    // one too, never in between.
    if (n > 1e-8)
      basis_.push_back(v * (1.0 / n));
  }
}

Mat3 CellConstraint::project(const Mat3 &gstar) const {
  Mat3 average = zero();
  for (const Mat3 &R : rotations_)
    average = add(average, R * gstar * R.transpose());
  average = average * (1.0 / static_cast<double>(rotations_.size()));
  // Rebuilt from its coordinates in the basis, so that elements the group
  // makes equal are equal to the last bit: a = b = c of a cubic cell computed
  // by one expression, not by sums in different orders.
  Mat3 out = zero();
  for (const Mat3 &e : basis_)
    out = add(out, e * inner(average, e));
  return out;
}

Mat3 CellConstraint::symmetrise(const Mat3 &A) const {
  const Mat3 U = A * upper_cholesky(A.transpose() * A).inverse();
  return U * upper_cholesky(project(A.transpose() * A));
}

Mat3 CellConstraint::moved(const Mat3 &A, const double *shift) const {
  const Mat3 g = A.transpose() * A;
  const Mat3 U = A * upper_cholesky(g).inverse();
  const Mat3 g0 = project(g);
  const double scale = std::sqrt(inner(g0, g0));
  Mat3 moved_g = zero();
  for (std::size_t j = 0; j < basis_.size(); ++j)
    moved_g =
        add(moved_g, basis_[j] * (inner(g0, basis_[j]) + scale * shift[3 + j]));
  const Vec3 turn{shift[0], shift[1], shift[2]};
  const double angle = turn.norm();
  const Mat3 R = angle > 0.0 ? rotation(turn, angle) : Mat3::identity();
  return R * U * upper_cholesky(moved_g);
}

std::vector<Mat3> CellConstraint::derivatives(const Mat3 &A) const {
  const Mat3 g = A.transpose() * A;
  const Mat3 U = A * upper_cholesky(g).inverse();
  const Mat3 g0 = project(g);
  const double scale = std::sqrt(inner(g0, g0));
  const Mat3 B = upper_cholesky(g0);
  const Mat3 Bi = B.inverse();
  const Mat3 at = U * B;
  std::vector<Mat3> out;
  for (std::size_t k = 0; k < 3; ++k)
    out.push_back(generator(k) * at);
  // G = B^T B with B upper triangular: dG = dB^T B + B^T dB, so with
  // X = dB B^-1, upper triangular, B^-T dG B^-1 = X^T + X, and X is its
  // strict upper triangle with half its diagonal.
  for (const Mat3 &e : basis_) {
    const Mat3 y = Bi.transpose() * (e * scale) * Bi;
    Mat3 x = zero();
    for (std::size_t i = 0; i < 3; ++i) {
      x(i, i) = 0.5 * y(i, i);
      for (std::size_t j = i + 1; j < 3; ++j)
        x(i, j) = y(i, j);
    }
    out.push_back(U * (x * B));
  }
  return out;
}

double CellConstraint::misfit(const Mat3 &A) const {
  const Mat3 g = A.transpose() * A;
  const double size = largest(g);
  return size > 0.0 ? largest(g - project(g)) / size : 0.0;
}

} // namespace mxi

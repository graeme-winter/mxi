// A crystal's cell constrained to its space group, for refinement
// (graeme-winter/mxi#2; docs/outstanding.md item 14).
//
// A = U B, r = A h. The reciprocal metric G* = A^T A = B^T B decides the cell,
// U the orientation. A rotation R of the group, acting on fractional
// coordinates as x' = R x, takes h to R^T h, and the lattice keeps its lengths
// under it exactly when
//
//     R G* R^T = G*.
//
// Those conditions are linear in the six components of G*, so the metrics a
// group allows are a subspace of the symmetric matrices: the image of the
// average (1/n) sum R S R^T over the group, which is its projector. Its
// dimension is the number of independent cell parameters -- one for cubic,
// two for tetragonal, hexagonal and rhombohedral, three for orthorhombic, four
// for monoclinic, six for triclinic -- as cctbx's constraints give them,
// found from the rotations alone: no table of crystal systems, and any
// setting, the group's rotations being in the crystal's own basis.
//
// The parameters of a constrained crystal, at a base A that satisfies the
// group:
//
//   three   small rotations of U about the frame's x, y and z, in radians;
//   n       shifts of G* along an orthonormal basis E_j of that subspace,
//           each scaled by |G*| so that a shift is a relative change:
//           G* = G*_0 + |G*_0| sum_j s_j E_j, and B its upper Cholesky factor.
//
// Refinement works in the nine elements of A as before -- the Jacobian, the
// normal equations, the finite differences that check them -- and takes the
// constrained parameters through dA/dp (derivatives(), analytical; the tests
// hold it to finite differences of moved()). Each step is then made by
// moved(), exactly, so the cell keeps the group's form to rounding however
// many steps are taken.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "linalg.hh"

namespace mxi {

class CellConstraint {
public:
  //: The group's rotations, integer matrices on fractional coordinates, row
  //: major, x' = R x, in the crystal's basis (symmetry.hh: rotations_of_hall).
  explicit CellConstraint(
      const std::vector<std::array<std::int32_t, 9>> &rotations);

  //: Independent cell parameters: 1 for cubic to 6 for triclinic.
  std::size_t cell_parameters() const { return basis_.size(); }
  //: Those, and the three of orientation.
  std::size_t parameters() const { return 3 + basis_.size(); }
  //: Whether the group constrains the cell at all: not for P 1 or P -1.
  bool constrains() const { return basis_.size() < 6; }

  //: G* averaged over the group's rotations: the metric of the group nearest
  //: it, and G* itself if it has the group's form already.
  Mat3 project(const Mat3 &gstar) const;
  //: A made to satisfy the group, its orientation kept: U from A = U B, B
  //: the Cholesky factor of the projected G*.
  Mat3 symmetrise(const Mat3 &A) const;
  //: A moved by the parameters, `shift` holding parameters() of them -- the
  //: three rotations, then the cell's -- exactly, from symmetrise(A).
  Mat3 moved(const Mat3 &A, const double *shift) const;
  //: dA/dp at p = 0, one matrix a parameter, in the order of moved().
  std::vector<Mat3> derivatives(const Mat3 &A) const;
  //: How far A's metric is from the group's form: the largest element of
  //: G* - project(G*), over the largest element of G*.
  double misfit(const Mat3 &A) const;

private:
  std::vector<Mat3> rotations_;
  std::vector<Mat3> basis_; //: orthonormal, in the Frobenius inner product
};

//: The upper-triangular B with B^T B = G, by Cholesky; G positive definite.
Mat3 upper_cholesky(const Mat3 &g);

} // namespace mxi

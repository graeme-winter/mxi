#pragma once

// Space groups and changes of basis, for scaling and what follows it.
//
// gemmi does the group theory -- operators, the reciprocal asymmetric unit,
// absences -- behind this header, so that it is included in one file here
// rather than everywhere a Miller index is grouped.

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "expt.hh"
#include "refl.hh"

namespace mxi {

using Miller = std::array<std::int32_t, 3>;

class SpaceGroup {
public:
  //: From a name, "I 2 3" or "P 1 21 1", or a number, "197".
  static SpaceGroup from_name(const std::string &name);
  //: From a Hall symbol, as an .expt holds it: " P 1", " I 2 2 3".
  static SpaceGroup from_hall(const std::string &hall);

  std::string name() const; //: Hermann-Mauguin, "I 2 3"
  std::string hall() const; //: as an .expt holds it
  std::string laue() const; //: the Laue class, "m-3"
  std::int32_t number() const;
  //: Operations of the point group, without centring: 12 for I 2 3.
  std::size_t order() const;
  //: Those operations' rotations, integer matrices on fractional
  //: coordinates, row major: x' = R x.
  std::vector<std::array<std::int32_t, 9>> rotations() const;

  //: The symmetry-unique index of hkl, Friedel mates merged: the index that
  //: groups every observation of one reflection for scaling.
  Miller unique(const Miller &hkl) const;
  //: Whether hkl is the I+ of its Friedel pair -- an odd MTZ ISYM -- or
  //: centric, where the two are one reflection.
  bool friedel_plus(const Miller &hkl) const;
  //: Whether hkl is forbidden by centring or a screw axis or glide.
  bool absent(const Miller &hkl) const;
  bool centric(const Miller &hkl) const;
  //: Whether the group has a centre of symmetry: every reflection centric.
  bool centrosymmetric() const;
  //: Whether this is the group's reference setting, as the International
  //: Tables give it: I 21 3, P 1 21 1, R 3 on hexagonal axes; not I 1 2 1.
  bool reference_setting() const;

private:
  struct Impl;
  std::shared_ptr<const Impl> impl_;
};

//: A change of basis in DIALS' notation, the new axes in terms of the old:
//: "b+c,a+c,a+b" takes the primitive cell of a body-centred cubic lattice to
//: its conventional one. Coefficients may be fractions, "-1/2a+1/2b+1/2c".
class ChangeOfBasis {
public:
  static ChangeOfBasis parse(const std::string &text);
  //: The column of M for each new axis: new axis j = sum_i M(i, j) old axis i.
  Mat3 M;
  //: hkl in the new basis, M^T hkl. Refused, not rounded, if it is not
  //: integral: that means the new cell is not a supercell of the old.
  Miller apply(const Miller &hkl) const;
  //: The reciprocal matrix in the new basis, A M^-T; every scan point too.
  void apply(Crystal &crystal) const;
};

//: Every row's miller_index in the new basis, and the crystals of the
//: experiments; with the space group recorded on each crystal.
void reindex(ExperimentList &experiments, Table &reflections,
             const ChangeOfBasis &cb, const SpaceGroup &group);

//: The change of basis in DIALS' notation, "a,-b,-c": each new axis in
//: terms of the old, for integral coefficients.
std::string describe(const ChangeOfBasis &cb);

//: The change of basis taking `other`'s lattice to the setting nearest
//: `reference`'s: integer matrices with entries -1 to 1 and determinant +1
//: (handedness kept), the cell after each compared as mxi symmetry compares
//: sweeps' cells -- the largest of the edges' relative differences and the
//: angles' differences over 90 degrees -- the nearest kept, the identity
//: whenever it is as near. Sweeps indexed apart may take different, equally
//: valid bases for one lattice: a hexagonal lattice's a = b, alpha = beta =
//: 90 cell with gamma 60 or 120, the choice falling to whether alpha and beta
//: came out a little under 90 or a little over (Graeme, 25 November: ten
//: sweeps, two at 120, mxi symmetry refusing to pool them).
struct LatticeAlignment {
  ChangeOfBasis cb;
  double worst = 0.0; //: the measure after cb
  bool identity = true;
};
//: The identity whenever it already passes (`accept`, 2 per cent): a change
//: of basis that fits the cells' noise a little better may be a lattice
//: symmetry the crystal lacks -- on o1328's two domains, P 61, b,a,-c, the
//: indexing ambiguity of 6/m in a 6/mmm lattice, taken (26 November).
LatticeAlignment align_lattice(const Crystal &reference, const Crystal &other,
                               double accept = 0.02);

//: As reindex, but experiment `index` alone: its crystal, and the rows of
//: the table whose id is `index`; its space group as it was.
void reindex_experiment(ExperimentList &experiments, Table &reflections,
                        std::size_t index, const ChangeOfBasis &cb);

//: A rotation of the lattice, as an integer matrix acting on fractional
//: coordinates, row major: x' = R x. On Miller indices it acts as its
//: transpose, h' = R^T h.
using Rotation = std::array<std::int32_t, 9>;

//: The crystal's cell made to satisfy the group, as dials.symmetry leaves it:
//: a = b = c and every angle 90 for cubic, and so on -- the real-space metric
//: averaged over the group's rotations, (1/n) sum R^T G R, as cctbx's
//: average_unit_cell does, which needs no table of crystal systems and holds
//: in any setting. The orientation is kept: A = U B, U kept and B made anew
//: from the averaged cell. Every scan point too. A triclinic cell is as it was.
void regularise_cell(Crystal &crystal, const SpaceGroup &group);
Miller apply(const Rotation &r, const Miller &hkl);

//: The rotations the lattice's metric allows, within max_delta degrees of
//: obliquity (Le Page 1982, by gemmi's implementation after Zwart et al. 2006),
//: in the basis of `cell`; the identity first, inversion left out.
std::vector<Rotation> lattice_symmetry(const UnitCell &cell,
                                       double max_delta = 2.0);

//: Every subgroup of a group of rotations, the group itself and the trivial one
//: included. Each crystallographic point group is generated by two elements,
//: so the closures of all pairs are all of them.
std::vector<std::vector<Rotation>>
subgroups(const std::vector<Rotation> &group);

//: A Patterson group -- the rotations given, with inversion -- in its
//: reference setting, and the change of basis to it from the rotations'
//: basis, which must be a primitive cell. The conventional axes lie along the
//: group's rotation axes, or for a monoclinic group in the plane perpendicular
//: to its axis, so the candidates are the short lattice vectors some rotation
//: fixes or reverses; of those settings that match, the one with the least
//: total of coefficients, and for a monoclinic group beta nearest 90.
struct Setting {
  SpaceGroup group;
  ChangeOfBasis cb;
  std::string cb_text; //: in DIALS' notation, "b+c,a+c,a+b"
};
//: The cell after a change of basis: the new axes, columns of M, measured
//: in the old metric.
UnitCell reindexed_cell(const UnitCell &cell, const ChangeOfBasis &cb);
//: d of hkl in a cell.
double d_spacing(const UnitCell &cell, const Miller &hkl);

std::optional<Setting> reference_setting(const std::vector<Rotation> &rotations,
                                         const UnitCell &cell);

//: The space groups in their reference settings whose Patterson group is
//: `patterson`: the candidates once the Laue group and lattice are known,
//: lowest number first. Those of proper rotations only -- macromolecules
//: being chiral -- unless proper_only is false, for a small molecule, when
//: those with a centre, mirrors and glides too.
std::vector<SpaceGroup> space_groups_with_patterson(const SpaceGroup &patterson,
                                                    bool proper_only = true);

//: The rotations of the group a Hall symbol describes, in the basis it
//: describes them in -- an .expt's space_group_hall in whatever setting its
//: crystal is in, tabulated or not; the identity first.
std::vector<Rotation> rotations_of_hall(const std::string &hall);
//: Whether two Hall symbols describe one group in one basis.
bool same_group(const std::string &hall_a, const std::string &hall_b);
//: The lattice centring of the group a Hall symbol describes: P, A, B, C, I,
//: F, or R for a rhombohedral lattice on hexagonal axes.
char centring_of_hall(const std::string &hall);
//: The change of basis from a centred cell's conventional axes to a primitive
//: cell of its lattice, as DIALS and mxi index take them: for I, -a+b+c over
//: two, a-b+c over two, a+b-c over two; P the identity.
ChangeOfBasis primitive_basis(char centring);

//: A crystal's setting in a space group given (mxi index and mxi refine
//: --space-group; graeme-winter/mxi#2): the change of basis from the
//: crystal's, its cell after it, and how far that cell is from the group's
//: form, by cell_difference to the group's average of it.
struct GroupSetting {
  ChangeOfBasis cb;
  std::string cb_text; //: in DIALS' notation
  SpaceGroup group;    //: as given, in its reference setting
  UnitCell cell;       //: after cb, before it is made to have the group's form
  double misfit = 0.0;
  double from_known = 0.0; //: cell_difference to the known cell, if one
};
//: The change of basis taking a crystal to `group`'s reference setting: from
//: the crystal's own setting (its space_group_hall: any centring, any group)
//: to a primitive cell of its lattice, then of the lattice's symmetry within
//: max_delta degrees of obliquity (Le Page), a subgroup whose Patterson group
//: is `group`'s, to that group's reference setting (reference_setting). Of
//: every such subgroup, and every permutation of the axes with signs that
//: keeps the Patterson group, the setting whose cell is nearest `known`
//: where a known cell is given -- its edges taken as given, so a P 2 2 21
//: cell of 50, 60, 40 A puts the screw axis along the 40 -- and otherwise
//: the reference setting of the subgroup whose cell fits it best. None if the
//: lattice has no such symmetry within max_delta, or `group` is not in its
//: reference setting.
std::optional<GroupSetting> group_setting(const Crystal &crystal,
                                          const SpaceGroup &group,
                                          const UnitCell *known = nullptr,
                                          double max_delta = 5.0);

} // namespace mxi

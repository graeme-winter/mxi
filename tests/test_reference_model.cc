// A reference structure for mxi symmetry (src/reference_model.cc): planted
// data, indexed the other way round from a model, are found to be so.

#include <gemmi/it92.hpp>
#include <gemmi/pdb.hpp>
#include <gemmi/sfcalc.hpp>
#include <gemmi/unitcell.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "check.hh"
#include "reference_model.hh"

using namespace mxi;

namespace {

// A small model in P 61, the cell of 9FGO: forty atoms at random.
std::string write_model(const std::string &group, const std::string &name) {
  // The system's temporary directory, not /tmp, which Windows has not
  // (graeme-winter/mxi's Windows build, 29 November).
  const std::string path = (std::filesystem::temp_directory_path() /
                            ("mxi_test_reference_" + name + ".pdb"))
                               .string();
  std::ofstream f(path);
  char line[96];
  std::snprintf(line, sizeof line,
                "CRYST1   61.544   61.544   78.932  90.00  90.00 120.00 %-11s"
                "\n",
                group.c_str());
  f << line;
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int k = 0; k < 40; ++k) {
    // Fractional to orthogonal, the PDB's convention for a hexagonal cell.
    const double x = u(rng), y = u(rng), z = u(rng);
    const double a = 61.544, c = 78.932;
    const double ox = a * x - 0.5 * a * y, oy = a * std::sqrt(3.0) / 2.0 * y,
                 oz = c * z;
    std::snprintf(line, sizeof line,
                  "ATOM  %5d  C   ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00   "
                  "        C\n",
                  k + 1, k + 1, ox, oy, oz);
    f << line;
  }
  f << "END\n";
  return path;
}

struct Planted {
  std::vector<Miller> hkl;
  std::vector<double> i, d;
};

// Data whose index h has the model's |F|^2 at apply(planted, h): indexed
// "the other way round" by that rotation.
Planted plant(const std::string &path, const Rotation &planted) {
  const gemmi::Structure st = gemmi::read_pdb_file(path);
  gemmi::StructureFactorCalculator<gemmi::IT92<double>> calc(st.cell);
  Planted p;
  for (int h = -12; h <= 12; ++h)
    for (int k = -12; k <= 12; ++k)
      for (int l = -16; l <= 16; ++l) {
        const double d = st.cell.calculate_d({h, k, l});
        if (!(d >= 2.5 && d <= 20.0))
          continue;
        const Miller m = mxi::apply(planted, Miller{h, k, l});
        p.hkl.push_back({h, k, l});
        p.d.push_back(d);
        p.i.push_back(std::norm(
            calc.calculate_sf_from_model(st.models[0], {m[0], m[1], m[2]})));
      }
  return p;
}

const UnitCell hexagonal{61.544, 61.544, 78.932, 90.0, 90.0, 120.0};

} // namespace

TEST(the_reference_finds_data_indexed_the_other_way_round) {
  const std::string path = write_model("P 61", "p61");
  const Rotation other{0, 1, 0, 1, 0, 0, 0, 0, -1}; // h,k,l -> k,h,-l
  const Planted p = plant(path, other);
  const ReferenceResult r =
      compare_with_reference(path, hexagonal, "P 61", p.hkl, p.i, p.d);
  check::is_true(r.space_group == "P 61", "the model's group");
  check::equal(static_cast<std::int64_t>(r.indexings.size()), 2,
               "P 61 in a hexagonal lattice: two indexings");
  check::is_true(r.indexings[0].text == "k,h,-l", "the planted one");
  check::close(r.indexings[0].cc, 1.0, 1e-6, "the planted one agrees exactly");
  check::is_true(r.indexings[1].cc < 0.5, "the other does not");
  check::is_true(r.d_max <= 10.0 && r.d_min >= 3.0, "10 to 3 A by default");
  check::is_true(reference_margin_sigmas(r) > 20.0,
                 "the margin many standard errors");
  // Reindexed by its change of basis, every index is where the rotation
  // takes it: so the data then agree with the model as indexed.
  const ChangeOfBasis cb = change_of_basis(r.indexings[0].rotation);
  for (std::size_t k = 0; k < p.hkl.size(); k += 97)
    check::is_true(cb.apply(p.hkl[k]) == mxi::apply(other, p.hkl[k]),
                   "the change of basis maps the indices as the rotation");
}

TEST(data_indexed_as_the_reference_keep_their_indexing) {
  const std::string path = write_model("P 61", "same");
  const Planted p = plant(path, Rotation{1, 0, 0, 0, 1, 0, 0, 0, 1});
  const ReferenceResult r =
      compare_with_reference(path, hexagonal, "P 61", p.hkl, p.i, p.d);
  check::is_true(r.indexings[0].text == "h,k,l", "the identity");
  check::close(r.indexings[0].cc, 1.0, 1e-6, "exactly");
}

TEST(a_group_with_the_lattices_whole_symmetry_has_one_indexing) {
  const std::string path = write_model("P 6 2 2", "p622");
  const Planted p = plant(path, Rotation{1, 0, 0, 0, 1, 0, 0, 0, 1});
  const ReferenceResult r =
      compare_with_reference(path, hexagonal, "P 6 2 2", p.hkl, p.i, p.d);
  check::equal(static_cast<std::int64_t>(r.indexings.size()), 1,
               "nothing to choose");
}

TEST(a_reference_of_another_cell_is_refused) {
  const std::string path = write_model("P 61", "cell");
  const Planted p = plant(path, Rotation{1, 0, 0, 0, 1, 0, 0, 0, 1});
  const UnitCell longer{61.544, 61.544, 85.0, 90.0, 90.0, 120.0};
  bool refused = false;
  try {
    compare_with_reference(path, longer, "P 61", p.hkl, p.i, p.d);
  } catch (const std::exception &e) {
    refused = std::string(e.what()).find("not the data's") != std::string::npos;
  }
  check::is_true(refused, "a cell 8 per cent longer is not this crystal's");
}

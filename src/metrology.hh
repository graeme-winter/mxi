// Where a detector's modules are, from where they are said to be.
//
// A panel is modelled as one flat grid of pixels, the modules' gaps whole
// numbers of them. The modules are mounted to some hundredths of a millimetre
// of that: on an EIGER2 16M, placed by sixteen insulin crystals at once, they
// are out by 0.14 pixels rms, their gaps wider than stated by 0.1 to 0.4, and
// turned by up to a milliradian, where a strong spot's centroid is good to
// 0.02 -- and refinement, with one rigid panel, can take up none of it.
//
// A spot that belongs at a place P on the ideal grid is RECORDED, in the
// module holding P, at
//
//     p = P + shift + turn x (P - centre)
//
// with the module's own shift, in pixels, and turn, in radians about its
// centre, positive from fast towards slow. It is this way round because it is
// how it is measured: observed less calculated, module by module. So the
// correction is the last step from millimetres to pixels, after the parallax,
// and the first from pixels to millimetres. docs/metrology.md.

#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace mxi {

namespace json {
class Value;
}

struct ModuleMap {
  std::int64_t count[2] = {0, 0}; //: modules along fast, along slow
  std::int64_t size[2] = {0, 0};  //: of one, pixels
  std::int64_t gap[2] = {0, 0};   //: between two, pixels, as stated

  struct Shift {
    double fast = 0.0, slow = 0.0; //: pixels
    double turn = 0.0;             //: radians
  };
  std::vector<Shift> shift; //: along fast first

  //: The module a place is in. A gap is half each neighbour's; what is off the
  //: grid is the nearest module's.
  template <typename T> std::size_t module_of(T fast, T slow) const {
    const T at[2] = {fast, slow};
    std::int64_t index[2];
    for (std::size_t k = 0; k < 2; ++k) {
      const T pitch = static_cast<T>(size[k] + gap[k]);
      const T from = (at[k] + T(0.5) * static_cast<T>(gap[k])) / pitch;
      // Compared before it is made an integer: a wild prediction, or a nan,
      // has no integer to be.
      index[k] = !(from > T(0)) ? 0
                 : from >= static_cast<T>(count[k])
                     ? count[k] - 1
                     : static_cast<std::int64_t>(from);
    }
    return static_cast<std::size_t>(index[1] * count[0] + index[0]);
  }

  //: The module's centre, in pixels.
  template <typename T> std::pair<T, T> centre_of(std::size_t module) const {
    const auto m = static_cast<std::int64_t>(module);
    return {static_cast<T>((m % count[0]) * (size[0] + gap[0])) +
                T(0.5) * static_cast<T>(size[0]),
            static_cast<T>((m / count[0]) * (size[1] + gap[1])) +
                T(0.5) * static_cast<T>(size[1])};
  }

  //: Where a place on the ideal grid is recorded, and the ideal place of what
  //: was recorded: each the other's inverse to rounding, but for a place in the
  //: middle of a gap, where nothing is recorded, that the shift takes into the
  //: other half.
  template <typename T> std::pair<T, T> recorded(T fast, T slow) const {
    const std::size_t m = module_of(fast, slow);
    const auto c = centre_of<T>(m);
    const T t = static_cast<T>(shift[m].turn);
    return {fast + static_cast<T>(shift[m].fast) - t * (slow - c.second),
            slow + static_cast<T>(shift[m].slow) + t * (fast - c.first)};
  }
  std::pair<double, double> ideal(double fast, double slow) const;

  //: d(recorded) / d(ideal) applied on the left of a row-major 2 x 2, at a
  //: place on the ideal grid.
  void chain(double fast, double slow, double jacobian[4]) const;

  bool operator==(const ModuleMap &other) const;
  //: The rms shift, pixels, over the modules; the largest turn, radians.
  double rms() const;
  double largest_turn() const;
};

//: The file mxi-modules --metrology writes (docs/metrology.md), JSON: read and
//: checked, every module there and every number finite. Throws
//: std::runtime_error saying what is wrong.
struct Metrology {
  ModuleMap map;
  std::int64_t image_size[2] = {0, 0};
  std::size_t placed = 0; //: modules measured; the rest follow the trend
  std::string source;     //: what it was made from, as the file says
};
Metrology read_metrology(const std::string &path);

//: As the panel's entry in an experiment list: mxi_modules, which other
//: programs pass over as they do mxi_sample_offset.
json::Value module_map_to_json(const ModuleMap &map);
ModuleMap module_map_from_json(const json::Value &value);

//: "28 of 32 modules placed, 0.31 pixels rms, turned by up to 0.9 mrad".
std::string describe_metrology(const Metrology &metrology);

} // namespace mxi

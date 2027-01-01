#include "metrology.hh"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "json.hh"

namespace mxi {

std::pair<double, double> ModuleMap::ideal(double fast, double slow) const {
  const std::size_t m = module_of(fast, slow);
  const auto c = centre_of<double>(m);
  // p - c - s = (1 + T)(P - c), T the turn: the 2 x 2 inverted, not its sign
  // changed, so that this and `recorded` undo one another.
  const double t = shift[m].turn, k = 1.0 / (1.0 + t * t);
  const double u = fast - c.first - shift[m].fast,
               v = slow - c.second - shift[m].slow;
  return {c.first + k * (u + t * v), c.second + k * (v - t * u)};
}

void ModuleMap::chain(double fast, double slow, double jacobian[4]) const {
  const double t = shift[module_of(fast, slow)].turn;
  const double a = jacobian[0], b = jacobian[1], c = jacobian[2],
               d = jacobian[3];
  jacobian[0] = a - t * c;
  jacobian[1] = b - t * d;
  jacobian[2] = c + t * a;
  jacobian[3] = d + t * b;
}

bool ModuleMap::operator==(const ModuleMap &other) const {
  return std::equal(count, count + 2, other.count) &&
         std::equal(size, size + 2, other.size) &&
         std::equal(gap, gap + 2, other.gap) &&
         std::equal(shift.begin(), shift.end(), other.shift.begin(),
                    other.shift.end(), [](const Shift &a, const Shift &b) {
                      return a.fast == b.fast && a.slow == b.slow &&
                             a.turn == b.turn;
                    });
}

double ModuleMap::rms() const {
  double sum = 0.0;
  for (const Shift &s : shift)
    sum += s.fast * s.fast + s.slow * s.slow;
  return shift.empty()
             ? 0.0
             : std::sqrt(sum / (2.0 * static_cast<double>(shift.size())));
}

double ModuleMap::largest_turn() const {
  double most = 0.0;
  for (const Shift &s : shift)
    most = std::fmax(most, std::abs(s.turn));
  return most;
}

namespace {

void two(const json::Value &v, const char *what, std::int64_t least,
         std::int64_t out[2]) {
  const std::vector<double> n = v.numbers();
  if (n.size() != 2 || !(n[0] >= static_cast<double>(least)) ||
      !(n[1] >= static_cast<double>(least)) || n[0] != std::floor(n[0]) ||
      n[1] != std::floor(n[1]) || n[0] > 1e6 || n[1] > 1e6)
    throw std::runtime_error(std::string("modules: ") + what +
                             " must be two whole numbers, " +
                             std::to_string(least) + " or more");
  out[0] = static_cast<std::int64_t>(n[0]);
  out[1] = static_cast<std::int64_t>(n[1]);
}

ModuleMap::Shift shift_from(double fast, double slow, double turn_mrad) {
  // Far past any detector's: pixels in place of millimetres, a sign of a file
  // that is not what it says.
  if (!std::isfinite(fast) || !std::isfinite(slow) ||
      !std::isfinite(turn_mrad) || std::abs(fast) > 20.0 ||
      std::abs(slow) > 20.0 || std::abs(turn_mrad) > 20.0)
    throw std::runtime_error("modules: a shift past 20 pixels or 20 mrad, or "
                             "not a number");
  return {fast, slow, turn_mrad * 1e-3};
}

} // namespace

json::Value module_map_to_json(const ModuleMap &map) {
  const auto pair = [](const std::int64_t v[2]) {
    return json::Value(json::Array{json::Value(v[0]), json::Value(v[1])});
  };
  // One flat list, three numbers a module: an array of one length whatever
  // reads it, and the .rflx's as a data set.
  json::Array shifts;
  for (const ModuleMap::Shift &s : map.shift) {
    shifts.push_back(json::Value(s.fast));
    shifts.push_back(json::Value(s.slow));
    shifts.push_back(json::Value(s.turn * 1e3));
  }
  json::Object o;
  o["count"] = pair(map.count);
  o["size"] = pair(map.size);
  o["gap"] = pair(map.gap);
  o["shift_px_px_mrad"] = json::Value(std::move(shifts));
  return json::Value(std::move(o));
}

ModuleMap module_map_from_json(const json::Value &value) {
  ModuleMap map;
  two(value["count"], "count", 1, map.count);
  two(value["size"], "size", 1, map.size);
  two(value["gap"], "gap", 0, map.gap);
  const std::vector<double> n = value["shift_px_px_mrad"].numbers();
  if (n.size() != static_cast<std::size_t>(3 * map.count[0] * map.count[1]))
    throw std::runtime_error("modules: not three numbers for every module");
  for (std::size_t i = 0; i < n.size(); i += 3)
    map.shift.push_back(shift_from(n[i], n[i + 1], n[i + 2]));
  return map;
}

Metrology read_metrology(const std::string &path) {
  const json::Value v = json::parse_file(path);
  if (!v.is_object() || v["schema"].as_string() != "mxi-metrology/1")
    throw std::runtime_error(path + " is not a metrology file, as mxi-modules "
                                    "--metrology writes");
  Metrology out;
  try {
    two(v["image_size"], "image_size", 1, out.image_size);
    two(v["count"], "count", 1, out.map.count);
    two(v["size"], "size", 1, out.map.size);
    two(v["gap"], "gap", 0, out.map.gap);
    for (std::size_t k = 0; k < 2; ++k) {
      if (out.map.count[k] * (out.map.size[k] + out.map.gap[k]) -
              out.map.gap[k] !=
          out.image_size[k])
        throw std::runtime_error("modules: they do not make up the image");
    }
    const auto n =
        static_cast<std::size_t>(out.map.count[0] * out.map.count[1]);
    out.map.shift.resize(n);
    std::vector<bool> seen(n, false);
    if (!v["modules"].is_array())
      throw std::runtime_error("modules: none listed");
    for (const json::Value &m : v["modules"].as_array()) {
      const double across = m["across"].as_number(),
                   down = m["down"].as_number();
      if (!(across >= 1.0) || !(down >= 1.0) ||
          across > static_cast<double>(out.map.count[0]) ||
          down > static_cast<double>(out.map.count[1]))
        throw std::runtime_error("modules: one is off the detector");
      const std::size_t at = static_cast<std::size_t>(
          (static_cast<std::int64_t>(down) - 1) * out.map.count[0] +
          static_cast<std::int64_t>(across) - 1);
      const std::vector<double> s = m["shift_px"].numbers();
      if (s.size() != 2 || !m["turn_mrad"].is_number())
        throw std::runtime_error("modules: one has no shift_px or turn_mrad");
      if (seen[at])
        throw std::runtime_error("modules: one is listed twice");
      seen[at] = true;
      out.map.shift[at] = shift_from(s[0], s[1], m["turn_mrad"].as_number());
      if (m["placed"].as_bool())
        ++out.placed;
    }
    if (std::find(seen.begin(), seen.end(), false) != seen.end())
      throw std::runtime_error("modules: not every one is listed");
  } catch (const std::runtime_error &e) {
    throw std::runtime_error(path + ": " + e.what());
  }
  out.source = v["source"].as_string();
  return out;
}

std::string describe_metrology(const Metrology &metrology) {
  char text[160];
  std::snprintf(text, sizeof text,
                "%zu of %zu modules placed, %.2f pixels rms, turned by up to "
                "%.2f mrad",
                metrology.placed, metrology.map.shift.size(),
                metrology.map.rms(), 1e3 * metrology.map.largest_turn());
  return text;
}

} // namespace mxi

// mxi import: an experiment list from an NXmx HDF5 master file, as
// dials.import writes it, so that the chain needs nothing of DIALS's. What the
// file gets wrong or leaves out, the overrides say.

#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "args.hh"
#include "expt.hh"
#include "json.hh"
#include "log_mirror.hh"
#include "metrology.hh"
#include "nxmx_import.hh"
#include "output.hh"
#include "processing.hh"
#include "rflx.hh"

namespace {

const char *kUsage =
    "usage: mxi import MASTER [MASTER ...] [options]\n"
    "  -j, --threads N   threads for everything this does in parallel; 0, "
    "every\n"
    "                    core this job may use (0)\n"
    "  An experiment list -- beam, detector, goniometer, scan, image set -- "
    "from\n"
    "  NXmx HDF5 master files, as dials.import writes it: one experiment a\n"
    "  master, each sweep with models of its own. The options apply to every\n"
    "  master alike.\n"
    "  -o, --output PATH     where to write it: a .rflx (imported.rflx), or "
    "an\n"
    "                        .expt, JSON, as dials.import writes it\n"
    "  --wavelength A        the wavelength, for a file without or with a "
    "wrong one\n"
    "  --distance MM         the detector distance, along the panel's normal\n"
    "  --beam-centre X,Y     where the beam meets the detector, in pixels, "
    "fast and\n"
    "                        slow: the detector moved in its plane to put it "
    "there\n"
    "  --mu M                the sensor's attenuation coefficient, 1/mm, for "
    "a\n"
    "                        material not tabulated\n"
    "  --trusted-max N       the top of the trusted range, for a file with no\n"
    "                        saturation value\n"
    "  --metrology FILE      where the detector's modules are, as mxi-modules\n"
    "                        --metrology measured them: each one's shift and\n"
    "                        turn, in every step after this\n"
    "  --image-range A,B     only images A to B, counting from 1\n"
    "  --split N             each sweep as N sweeps of consecutive images, as\n"
    "                        even as they can be: partials at the joins, a "
    "big\n"
    "                        set as many small ones, for testing\n";

std::vector<double> pair_of(const std::string &text, const char *what) {
  const std::size_t comma = text.find(',');
  if (comma == std::string::npos)
    throw std::runtime_error(std::string(what) +
                             " wants two numbers, as X,Y: not '" + text + "'");
  return {std::stod(text.substr(0, comma)), std::stod(text.substr(comma + 1))};
}

} // namespace

//: What was read from one master, for a person to check against what they know.
void describe(const std::string &master, const mxi::json::Value &expt,
              const std::vector<std::string> &notes) {
  using namespace mxi;
  const auto &e = expt.as_object();
  const auto num = [](const json::Value &v) { return v.as_number(); };
  mxi::print("mxi import: %s\n", master.c_str());
  mxi::print("  wavelength %.6f A\n",
             num(e.at("beam").as_array()[0].as_object().at("wavelength")));
  for (const json::Value &pv :
       e.at("detector").as_array()[0].as_object().at("panels").as_array()) {
    const auto &p = pv.as_object();
    const auto a = [&](const char *k, std::int32_t i) {
      return num(p.at(k).as_array()[i]);
    };
    const double fx = a("fast_axis", 0), fy = a("fast_axis", 1),
                 fz = a("fast_axis", 2);
    const double sx = a("slow_axis", 0), sy = a("slow_axis", 1),
                 sz = a("slow_axis", 2);
    const double ox = a("origin", 0), oy = a("origin", 1), oz = a("origin", 2);
    double nx = fy * sz - fz * sy, ny = fz * sx - fx * sz,
           nz = fx * sy - fy * sx;
    const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
    nx /= nn, ny /= nn, nz /= nn;
    const double d = ox * nx + oy * ny + oz * nz;
    // Where the beam, along -z, meets the plane: t (0,0,-1).n = d.
    mxi::print("  panel %s: %" PRId64 " x %" PRId64
               " pixels of %.4f x %.4f mm, %s %.3f "
               "mm thick, mu %.4f/mm\n",
               p.at("name").as_string().c_str(),
               static_cast<std::int64_t>(a("image_size", 0)),
               static_cast<std::int64_t>(a("image_size", 1)),
               a("pixel_size", 0), a("pixel_size", 1),
               p.at("material").as_string().c_str(), num(p.at("thickness")),
               num(p.at("mu")));
    if (std::fabs(nz) > 1e-9) {
      const double t = d / (-nz);
      const double hx = -ox, hy = -oy, hz = -t - oz;
      const double bx = (hx * fx + hy * fy + hz * fz) / a("pixel_size", 0);
      const double by = (hx * sx + hy * sy + hz * sz) / a("pixel_size", 1);
      mxi::print("    distance %.3f mm; the beam meets it at pixel %.2f, "
                 "%.2f; trusted to %.0f\n",
                 std::fabs(d), bx, by, a("trusted_range", 1));
    }
  }
  const auto &g = e.at("goniometer").as_array()[0].as_object();
  mxi::print("  goniometer:");
  const auto &names = g.at("names").as_array();
  for (std::size_t i = 0; i < names.size(); ++i)
    mxi::print(" %s%s", names[i].as_string().c_str(),
               static_cast<std::int32_t>(i) ==
                       static_cast<std::int32_t>(num(g.at("scan_axis")))
                   ? " (scan)"
                   : "");
  mxi::print("\n");
  const auto &s = e.at("scan").as_array()[0].as_object();
  const auto &osc = s.at("properties").as_object().at("oscillation").as_array();
  const auto &range = s.at("image_range").as_array();
  const double width = osc.size() > 1 ? num(osc[1]) - num(osc[0]) : 0.0;
  mxi::print("  scan: images %" PRId64 " to %" PRId64
             ", from %.4f deg, %.4f deg each, "
             "%.1f deg in all\n",
             static_cast<std::int64_t>(num(range[0])),
             static_cast<std::int64_t>(num(range[1])),
             osc.empty() ? 0.0 : num(osc[0]), width,
             width * (num(range[1]) - num(range[0]) + 1.0));
  for (const std::string &n : notes)
    mxi::print("  note: %s\n", n.c_str());
}

// Each sweep split into n of consecutive images, as even as they can be (a
// difference of one at most): a scan and an image set each, the per-image
// properties and frame indices sliced, a new identifier; the beam, detector and
// goniometer shared. For testing (Graeme): partial reflections at the joins, a
// big set as many small ones.
mxi::json::Value split_sweeps(const mxi::json::Value &doc, std::size_t n) {
  using namespace mxi;
  json::Object out = doc.as_object();
  json::Array experiments, scans, imagesets;
  for (const json::Value &e : doc["experiment"].as_array()) {
    const auto si = static_cast<std::size_t>(e["scan"].as_number());
    const auto ii = static_cast<std::size_t>(e["imageset"].as_number());
    const json::Value &scan = doc["scan"].as_array().at(si);
    const json::Value &set = doc["imageset"].as_array().at(ii);
    const json::Array &range = scan["image_range"].as_array();
    const auto first = static_cast<std::int64_t>(range.at(0).as_number());
    const auto last = static_cast<std::int64_t>(range.at(1).as_number());
    const auto count = static_cast<std::size_t>(last - first + 1);
    if (n > count)
      throw std::runtime_error("--split " + std::to_string(n) +
                               ": a sweep has only " + std::to_string(count) +
                               " images");
    const auto slice = [&](const json::Value &v, std::size_t from,
                           std::size_t to) {
      if (!v.is_array() || v.as_array().size() != count)
        return v;
      const json::Array &a = v.as_array();
      return json::Value(
          json::Array(a.begin() + static_cast<std::int64_t>(from),
                      a.begin() + static_cast<std::int64_t>(to)));
    };
    for (std::size_t k = 0; k < n; ++k) {
      const std::size_t from = count * k / n, to = count * (k + 1) / n;
      json::Object sc = scan.as_object();
      sc["image_range"] = json::Value(
          json::Array{json::Value(static_cast<std::int64_t>(
                          first + static_cast<std::int64_t>(from))),
                      json::Value(static_cast<std::int64_t>(
                          first + static_cast<std::int64_t>(to) - 1))});
      if (scan["properties"].is_object()) {
        json::Object props;
        for (const auto &[key, value] : scan["properties"].as_object())
          props[key] = slice(value, from, to);
        sc["properties"] = json::Value(std::move(props));
      }
      sc["batch_offset"] = json::Value(std::int64_t{0});
      sc["valid_image_ranges"] = json::Value(json::Object{});
      json::Object is = set.as_object();
      if (set["single_file_indices"].is_array())
        is["single_file_indices"] = slice(set["single_file_indices"], from, to);
      json::Object x = e.as_object();
      x["scan"] = json::Value(static_cast<std::int64_t>(scans.size()));
      x["imageset"] = json::Value(static_cast<std::int64_t>(imagesets.size()));
      x["identifier"] = json::Value(new_identifier());
      scans.push_back(json::Value(std::move(sc)));
      imagesets.push_back(json::Value(std::move(is)));
      experiments.push_back(json::Value(std::move(x)));
    }
  }
  out["experiment"] = json::Value(std::move(experiments));
  out["scan"] = json::Value(std::move(scans));
  out["imageset"] = json::Value(std::move(imagesets));
  return json::Value(std::move(out));
}

// The program's entry, run by mxi (import) -- apps/mxi.cc.
int mxi_import_main(int argc, char **argv) {
  using namespace mxi;
  // Mirrored to mxi_import.log in the working directory, as every mxi program
  // and DIALS's own do; not for a run that only asks for help.
  if (!only_asks_for_help(argc, argv))
    mirror_to_log("mxi_import.log");
  const std::set<std::string> known = {"-o",
                                       "--output",
                                       "--wavelength",
                                       "--distance",
                                       "--beam-centre",
                                       "--mu",
                                       "--trusted-max",
                                       "--image-range",
                                       "--help",
                                       "--split",
                                       "--metrology"};
  const std::set<std::string> takes_value = {
      "-o",   "--output",      "--wavelength",  "--distance", "--beam-centre",
      "--mu", "--trusted-max", "--image-range", "--split",    "--metrology"};
  const Arguments args = parse_arguments(argc, argv, known, takes_value);
  if (args.has("--help")) {
    mxi::print("%s", kUsage);
    return 0;
  }
  if (!args.ok || args.positional.empty()) {
    if (!args.ok)
      mxi::eprint("mxi import: %s\n", args.error.c_str());
    mxi::eprint("%s", kUsage);
    return 2;
  }
  try {
    ImportOverrides o;
    if (args.has("--wavelength"))
      o.wavelength = args.number("--wavelength", 0.0);
    if (args.has("--distance"))
      o.distance = args.number("--distance", 0.0);
    if (args.has("--mu"))
      o.mu = args.number("--mu", 0.0);
    if (args.has("--trusted-max"))
      o.trusted_max = args.number("--trusted-max", 0.0);
    if (args.has("--beam-centre")) {
      const auto v = pair_of(args.value("--beam-centre", ""), "--beam-centre");
      o.beam_centre = std::array<double, 2>{v[0], v[1]};
    }
    if (args.has("--image-range")) {
      const auto v = pair_of(args.value("--image-range", ""), "--image-range");
      o.image_range = std::array<std::int32_t, 2>{
          static_cast<std::int32_t>(v[0]), static_cast<std::int32_t>(v[1])};
    }
    const rflx::Outputs out = rflx::outputs(args, "imported");
    // One experiment a master, each with models of its own, joined as
    // dials.import writes several sweeps; each described as it is read.
    std::vector<json::Value> lists;
    for (const std::string &master : args.positional) {
      std::vector<std::string> notes;
      lists.push_back(import_nxmx(master, o, &notes));
      describe(master, lists.back(), notes);
    }
    json::Value document = join_experiment_lists(lists);
    if (args.has("--metrology")) {
      const Metrology metrology = read_metrology(args.value("--metrology", ""));
      set_metrology(&document, metrology);
      mxi::print("The detector's modules as %s has them: %s\n",
                 args.value("--metrology", "").c_str(),
                 describe_metrology(metrology).c_str());
    }
    if (args.has("--split")) {
      const auto n = static_cast<std::size_t>(args.number("--split", 1.0));
      if (n < 1)
        throw std::runtime_error("--split wants a number of sweeps, 1 or more");
      if (n > 1) {
        document = split_sweeps(document, n);
        const json::Array &scans = document["scan"].as_array();
        mxi::print("Split into %zu sweeps:", scans.size());
        for (std::size_t k = 0; k < scans.size() && k < 6; ++k) {
          const json::Array &r = scans[k]["image_range"].as_array();
          mxi::print(" %" PRId64 "-%" PRId64,
                     static_cast<std::int64_t>(r.at(0).as_number()),
                     static_cast<std::int64_t>(r.at(1).as_number()));
        }
        mxi::print("%s\n", scans.size() > 6 ? " ..." : "");
      }
    }
    // The first step of the processing's summary: each sweep as imported.
    Summary summary("mxi_import", "");
    {
      const ExperimentList list = experiments_from_json(document);
      std::vector<json::Value> c_file, c_first, c_last, c_start, c_width,
          c_wavelength, c_distance, c_beam;
      for (std::size_t i = 0; i < list.size(); ++i) {
        const Experiment &e = list[i];
        const GeometryFigures g = geometry_figures(e);
        c_file.push_back(json::Value(
            i < args.positional.size() ? args.positional[i] : std::string()));
        c_first.push_back(
            json::Value(static_cast<std::int64_t>(e.scan.first_image)));
        c_last.push_back(
            json::Value(static_cast<std::int64_t>(e.scan.last_image)));
        c_start.push_back(json::Value(e.scan.osc_start));
        c_width.push_back(json::Value(e.scan.osc_width));
        c_wavelength.push_back(json::Value(g.wavelength));
        c_distance.push_back(json::Value(g.distance));
        c_beam.push_back(json::Value(
            json::Array{json::Value(g.beam_x), json::Value(g.beam_y)}));
      }
      summary.table("sweeps",
                    {"file", "first_image", "last_image", "osc_start_deg",
                     "osc_width_deg", "wavelength", "distance",
                     "beam_centre_px"},
                    {c_file, c_first, c_last, c_start, c_width, c_wavelength,
                     c_distance, c_beam});
    }
    const json::Value summary_document = summary.document();
    rflx::write_outputs(out, &document, nullptr, "mxi_import",
                        &summary_document);
    if (lists.size() > 1)
      mxi::print("%zu sweeps, one experiment each\n", lists.size());
    mxi::print("Wrote %s\n", rflx::describe(out, true, false).c_str());
    return 0;
  } catch (const std::exception &ex) {
    mxi::eprint("mxi import: %s\n", ex.what());
    return 1;
  }
}

// mxi show: the state of processing a file holds (docs/output.md) -- its
// models, its reflections by what has been done to them, and the summary each
// program left in it, in the order they ran -- as dials.show shows models, and
// more.

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "args.hh"
#include "expt.hh"
#include "output.hh"
#include "processing.hh"
#include "refl.hh"
#include "rflx.hh"
#include "symmetry.hh"

namespace mxi {

namespace {

void usage(const char *program) {
  mxi::print(
      "usage: %s FILE [REFL]\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n\n"
      "The state of processing FILE holds: a .rflx, or an .expt with its "
      ".refl if given.\n"
      "  the models: each sweep's images and geometry, each crystal's cell "
      "and space group\n"
      "  the reflections: how many, and what has been done to them\n"
      "  the summary: each program's figures and tables, in the order they "
      "ran (a .rflx's)\n"
      "Or only what is asked for, in that order -- any of:\n"
      "  --models          each sweep's images and geometry, each crystal\n"
      "  --unit-cell       each crystal's cell, a line each, nothing else:\n"
      "                    experiment, sweep, a b c alpha beta gamma, space "
      "group\n"
      "  --reflections     how many, and what has been done to them\n"
      "  --summary         every step's figures and tables\n"
      "  --step NAME       one step's -- scale, or mxi_scale -- as many as "
      "the\n"
      "                    summary records\n",
      program);
}

std::string number(const json::Value &v) {
  char text[64];
  if (v.is_integral())
    std::snprintf(text, sizeof text, "%" PRId64,
                  static_cast<std::int64_t>(v.as_number()));
  else
    std::snprintf(text, sizeof text, "%.6g", v.as_number());
  return text;
}

std::string value_text(const json::Value &v) {
  if (v.is_number())
    return number(v);
  if (v.is_string())
    return v.as_string();
  if (v.is_null())
    return "";
  if (v.is_array()) {
    std::string out;
    for (const json::Value &x : v.as_array())
      out += (out.empty() ? "" : " ") + value_text(x);
    return out;
  }
  if (v.is_object()) {
    std::string out;
    for (const auto &[name, x] : v.as_object())
      out += (out.empty() ? "" : "; ") + name + " " + value_text(x);
    return out;
  }
  return "";
}

bool is_table(const json::Value &v) {
  return v.is_object() && v["columns"].is_array();
}

void show_table(const std::string &name, const json::Value &t) {
  const json::Array &columns = t["columns"].as_array();
  std::vector<std::string> heads;
  std::vector<std::vector<std::string>> cells;
  std::size_t rows = 0;
  for (const json::Value &c : columns) {
    heads.push_back(c.as_string());
    std::vector<std::string> col;
    if (t[c.as_string()].is_array())
      for (const json::Value &x : t[c.as_string()].as_array())
        col.push_back(value_text(x));
    rows = std::max(rows, col.size());
    cells.push_back(std::move(col));
  }
  std::vector<std::size_t> width(heads.size());
  for (std::size_t c = 0; c < heads.size(); ++c) {
    width[c] = heads[c].size();
    for (const std::string &s : cells[c])
      width[c] = std::max(width[c], s.size());
  }
  mxi::print("    %s\n     ", name.c_str());
  for (std::size_t c = 0; c < heads.size(); ++c)
    mxi::print(" %*s", static_cast<std::int32_t>(width[c]), heads[c].c_str());
  mxi::print("\n");
  for (std::size_t r = 0; r < rows; ++r) {
    mxi::print("     ");
    for (std::size_t c = 0; c < heads.size(); ++c)
      mxi::print(" %*s", static_cast<std::int32_t>(width[c]),
                 r < cells[c].size() ? cells[c][r].c_str() : "");
    mxi::print("\n");
  }
}

void show_models(const ExperimentList &list) {
  // A sweep at a time -- its images and geometry once -- then each experiment
  // on it: a crystal, or the sweep's own experiment, crystal-less.
  std::map<std::size_t, std::vector<std::size_t>> by_sweep;
  for (std::size_t i = 0; i < list.size(); ++i)
    by_sweep[list.sweep(i)].push_back(i);
  mxi::print("Experiments: %zu, on %zu sweep%s\n", list.size(), by_sweep.size(),
             by_sweep.size() == 1 ? "" : "s");
  for (const auto &[sweep, members] : by_sweep) {
    const Experiment &e = list[members.front()];
    mxi::print("  sweep %zu: images %" PRId64 " to %" PRId64
               ", %.4f deg each from %.4f deg "
               "(%.1f deg in all); wavelength %.6f A\n",
               sweep, static_cast<std::int64_t>(e.scan.first_image),
               static_cast<std::int64_t>(e.scan.last_image), e.scan.osc_width,
               e.scan.osc_start,
               e.scan.osc_width * static_cast<double>(e.scan.num_images()),
               e.beam.wavelength);
    if (e.detector.size() > 0) {
      const Panel &p = e.detector[0];
      const Vec3 normal = p.fast.cross(p.slow);
      const double distance = std::fabs(p.origin.dot(normal / normal.norm()));
      mxi::print("    detector: %zu panel%s, distance %.3f mm",
                 e.detector.size(), e.detector.size() == 1 ? "" : "s",
                 distance);
      if (const auto hit = e.detector.intersect(e.beam.s0()))
        mxi::print(", the beam at pixel %.2f, %.2f", std::get<1>(*hit),
                   std::get<2>(*hit));
      if (p.modules)
        mxi::print("; its modules moved by %.2f pixels rms (--metrology)",
                   p.modules->rms());
      mxi::print("\n");
    }
    for (std::size_t i : members) {
      const Experiment &x = list[i];
      if (!x.crystal) {
        mxi::print("    experiment %zu: no crystal -- the sweep's own, its "
                   "unindexed spots\n",
                   i);
        continue;
      }
      const UnitCell c = x.crystal->cell();
      std::string group = x.crystal->space_group_hall;
      try {
        group = SpaceGroup::from_hall(x.crystal->space_group_hall).name();
      } catch (const std::exception &) {
      }
      mxi::print("    experiment %zu: %.3f %.3f %.3f A, %.3f %.3f %.3f deg; "
                 "%s%s\n",
                 i, c.a, c.b, c.c, c.alpha, c.beta, c.gamma, group.c_str(),
                 x.crystal->A_points.empty() ? "" : "; scan-varying");
      const ProfileBlock &profile =
          list.profiles.size() == list.size() ? list.profiles[i] : list.profile;
      if (profile.present)
        mxi::print("      profile model: sigma_b %.4f deg, sigma_m %.4f deg\n",
                   profile.sigma_b, profile.sigma_m);
    }
  }
}

void show_reflections(const Table &t) {
  mxi::print("Reflections: %zu\n", t.nrows);
  if (!t.has("flags") || t.nrows == 0)
    return;
  const Column &flags = t.at("flags");
  const bool has_id = t.has("id");
  struct Count {
    std::size_t rows = 0, strong = 0, indexed = 0, sum = 0, prf = 0, scaled = 0,
                outlier = 0;
  };
  std::map<std::int64_t, Count> by_id;
  for (std::size_t r = 0; r < t.nrows; ++r) {
    const std::int64_t f = flags.integer(r);
    Count &c =
        by_id[has_id ? static_cast<std::int64_t>(t.at("id").integer(r)) : 0];
    ++c.rows;
    c.strong += (f >> 5) & 1;
    c.indexed += (f >> 2) & 1;
    c.sum += (f >> 8) & 1;
    c.prf += (f >> 9) & 1;
    c.scaled += (f >> 26) & 1;
    c.outlier += (f >> 23) & 1;
  }
  mxi::print("  %4s %9s %9s %9s %9s %9s %9s %9s\n", "id", "rows", "strong",
             "indexed", "summed", "fitted", "scaled", "outliers");
  for (const auto &[id, c] : by_id)
    mxi::print("  %4" PRId64 " %9zu %9zu %9zu %9zu %9zu %9zu %9zu\n", id,
               c.rows, c.strong, c.indexed, c.sum, c.prf, c.scaled, c.outlier);
}

// Each crystal's cell, a line each and nothing else, to read or to cut: the
// experiment, its sweep, a b c alpha beta gamma, the space group last (its
// name has spaces). What the tutorial had grepped mxi show for (Graeme).
void show_cells(const ExperimentList &list) {
  mxi::print("# experiment sweep a b c alpha beta gamma space_group\n");
  for (std::size_t i = 0; i < list.size(); ++i) {
    const Experiment &x = list[i];
    if (!x.crystal)
      continue;
    const UnitCell c = x.crystal->cell();
    std::string group = x.crystal->space_group_hall;
    try {
      group = SpaceGroup::from_hall(x.crystal->space_group_hall).name();
    } catch (const std::exception &) {
    }
    mxi::print("%zu %zu %.3f %.3f %.3f %.3f %.3f %.3f %s\n", i, list.sweep(i),
               c.a, c.b, c.c, c.alpha, c.beta, c.gamma, group.c_str());
  }
}

void show_summary(const json::Value &summary, const std::string &only = "") {
  std::vector<json::Value> steps = Summary::steps(summary);
  if (!only.empty()) {
    std::vector<json::Value> kept;
    for (const json::Value &step : steps)
      if (step["program"].is_string() && step["program"].as_string() == only)
        kept.push_back(step);
    steps = kept;
  }
  mxi::print("Processing: %zu step%s\n", steps.size(),
             steps.size() == 1 ? "" : "s");
  for (const json::Value &step : steps) {
    mxi::print("  %s, %s\n", step["program"].as_string().c_str(),
               step["time"].is_string() ? step["time"].as_string().c_str()
                                        : "");
    for (const auto &[name, value] : step.as_object()) {
      if (name == "program" || name == "time" || is_table(value))
        continue;
      mxi::print("    %s: %s\n", name.c_str(), value_text(value).c_str());
    }
    for (const auto &[name, value] : step.as_object())
      if (is_table(value))
        show_table(name, value);
  }
}

} // namespace

int run_show(int argc, char **argv) {
  const std::set<std::string> known = {"--help",      "--models",
                                       "--unit-cell", "--reflections",
                                       "--summary",   "--step"};
  const std::set<std::string> takes_value = {"--step"};
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // A refused option said, not passed over: this had not looked, so that an
  // option it did not know was ignored whenever the files came first.
  if (!args.ok) {
    mxi::eprint("mxi show: %s\n", args.error.c_str());
    usage(argv[0]);
    return 2;
  }
  if (args.has("--help") || args.positional.empty() ||
      args.positional.size() > 2) {
    usage(argv[0]);
    return args.has("--help") ? 0 : 2;
  }
  // What to show: what is asked for, in the usual order; everything where
  // nothing is. --step is the summary, one step's.
  std::string step = args.value("--step", "");
  if (!step.empty() && step.rfind("mxi_", 0) != 0)
    step = "mxi_" + step;
  const bool cells = args.has("--unit-cell");
  const bool chosen = args.has("--models") || cells ||
                      args.has("--reflections") || args.has("--summary") ||
                      !step.empty();
  const bool models = !chosen || args.has("--models");
  const bool reflections = !chosen || args.has("--reflections");
  const bool summary = !chosen || args.has("--summary") || !step.empty();
  try {
    const std::string &first = args.positional[0];
    // The file's name heads what is read, not the cells alone: those go
    // into a file or another program as they are.
    if (models || reflections || summary)
      mxi::print("%s\n", first.c_str());
    const ExperimentList list = read_experiments(first);
    if (models)
      show_models(list);
    if (cells)
      show_cells(list);
    const std::string refl =
        args.positional.size() == 2 ? args.positional[1] : first;
    if (reflections && (refl != first || rflx::is_hdf5(first))) {
      try {
        show_reflections(read_reflections(refl));
      } catch (const std::exception &) {
        // An experiment list alone: nothing more to show.
      }
    }
    if (summary && rflx::is_hdf5(first)) {
      const auto held = rflx::read_summary(first);
      if (!held) {
        mxi::print("Processing: no summary in the file\n");
        if (!step.empty())
          return 1;
      } else if (!step.empty()) {
        bool any = false;
        for (const json::Value &s : Summary::steps(*held))
          any = any ||
                (s["program"].is_string() && s["program"].as_string() == step);
        if (!any) {
          mxi::eprint("mxi show: %s records no step %s\n", first.c_str(),
                      step.c_str());
          return 1;
        }
        show_summary(*held, step);
      } else {
        show_summary(*held);
      }
    }
    return 0;
  } catch (const std::exception &error) {
    mxi::eprint("mxi show: %s\n", error.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (show) -- apps/mxi.cc.
int mxi_show_main(int argc, char **argv) { return mxi::run_show(argc, argv); }

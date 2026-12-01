// mxi_index: index a strong spot list against an imported experiment.
//
//   mxi_index imported.expt strong.refl [options]
//
// Writes indexed.expt and indexed.refl, so the result can be compared against
// DIALS' own with `mxeq check indexed`.

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numbers>
#include <string>

#include <set>

#include "../src/expt.hh"
#include "../src/refl.hh"
#include "args.hh"
#include "fft.hh"
#include "index.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "processing.hh"
#include "refine.hh"
#include "rflx.hh"
#include "shoebox.hh"
#include "symmetry.hh"
#include "timing.hh"
#include "views.hh"

namespace mxi {

namespace {

void usage() {
  mxi::print(
      "usage: mxi index IMPORTED.expt STRONG.refl [options]\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "  --d-min D        resolution limit (default: from the data)\n"
      "  --max-cell A     longest cell edge (default: from spot spacing)\n"
      "  --known-cell a,b,c,alpha,beta,gamma  the cell the crystal is known "
      "to\n"
      "                   have: the basis chosen from those matching it (10\n"
      "                   per cent, 5 deg), as dials.index unit_cell=\n"
      "  --real-space-grid  the basis vectors found by the real-space grid\n"
      "                   search (Gildea et al. 2014) rather than the 3D FFT:\n"
      "                   the known cell's edge lengths in every direction --\n"
      "                   needs --known-cell; for sparse or multi-lattice "
      "data\n"
      "  --grid-step DEG  its directions' spacing (1.15, dials.index's)\n"
      "  --space-group NAME  the space group the crystal is known to have,\n"
      "                   \"I 21 3\", \"I213\" or \"199\", in its reference\n"
      "                   setting: the crystal written in it, its cell\n"
      "                   refined constrained to it, as dials.index\n"
      "                   space_group=; with --known-cell, that cell in this\n"
      "                   group's setting -- 78,78,78,90,90,90 and I213 for\n"
      "                   a 78 A body-centred cube\n"
      "  --known-space-group NAME  the same, by its older name\n"
      "  --grid N         FFT grid size, power of two (default: from d_min)\n"
      "  --timing         where the time went, by phase\n"
      "  --tolerance T    how far an index may fall from an integer (0.3)\n"
      "  --candidates N   basis vectors taken from the peak list (30)\n"
      "  -o PATH           where to write: one .rflx (indexed.rflx), or with\n"
      "                    a .refl the DIALS pair, as --output-expt, -refl\n"
      "  --output-expt P   the DIALS pair's experiment list (indexed.expt)\n"
      "  --output-refl P   the DIALS pair's reflections (indexed.refl)\n"
      "  --macrocycles N  assign/refine/re-assign cycles (3)\n"
      "  --max-lattices N  look for up to N lattices in one sweep -- crystals\n"
      "                    side by side in the beam -- each its own "
      "experiment,\n"
      "                    sharing the sweep's beam and detector (1)\n"
      "  --min-lattice-spots N  the fewest spots a lattice may index (50)\n"
      "  --ambiguous exclude|closest  a spot more than one lattice indexes:\n"
      "                    left out of refinement, unindexed (exclude), or\n"
      "                    given to the lattice it lies nearest (closest)\n"
      "  --no-keep-sweeps  the lattices alone; by default each sweep given is\n"
      "                    carried through first, crystal-less, its unindexed\n"
      "                    spots its own, the lattices after it\n"
      "                    (dials/dials#1029)\n"
      "  --ambiguity-sigma S  ambiguous: within S of each lattice's own RMS\n"
      "                    scatter of a second lattice's point (3)\n"
      "  --no-joint        several sweeps, each indexed on its own -- a "
      "crystal\n"
      "                    of its own, as dials.index joint=false: many\n"
      "                    crystals, which share no matrix\n"
      "  --shared-crystal  several sweeps: one crystal throughout, where by\n"
      "                   default the last cycle refines each sweep's apart\n"
      "  --all-reflections  refine on everything, not the stronger half\n"
      "  --verbose         also print the search: candidate vectors, the fit\n"
      "                    at each tolerance, and the cell before reduction\n"
      "  --quiet           accepted for older scripts; the search is no\n"
      "                    longer printed unless --verbose asks for it\n");
}

json::Value cell_json(const UnitCell &c) {
  return json::Value(json::Array{json::Value(c.a), json::Value(c.b),
                                 json::Value(c.c), json::Value(c.alpha),
                                 json::Value(c.beta), json::Value(c.gamma)});
}

// The geometry as the file came and as indexing left it: a wrong beam centre
// or distance shows here first.
void say_geometry(const char *now, const GeometryFigures &before,
                  const GeometryFigures &after) {
  mxi::print("Beam centre %.2f, %.2f px and distance %.3f mm as given; %s "
             "%.2f, %.2f px and %.3f mm\n",
             before.beam_x, before.beam_y, before.distance, now, after.beam_x,
             after.beam_y, after.distance);
}

// The several lattices index_lattices found, said and written.
std::int32_t report_lattices(const ExperimentList &sweep, Table &reflections,
                             const IndexOptions &options,
                             std::int32_t max_lattices, std::size_t min_spots,
                             Ambiguous ambiguous, double ambiguity_sigma,
                             bool keep_sweeps, const rflx::Outputs &out,
                             Summary &summary,
                             const std::vector<Crystal> &known = {},
                             const std::vector<std::string> &known_ids = {},
                             const ExperimentList *carried = nullptr) {
  if (sweep.size() != 1) {
    mxi::eprint("mxi index: --max-lattices takes one sweep for now, not %zu\n",
                sweep.size());
    return 2;
  }
  const LatticesResult r =
      index_lattices(sweep, reflections, options, max_lattices, min_spots,
                     ambiguous, ambiguity_sigma, known);
  for (std::size_t l = 0; l < r.found_in.size(); ++l) {
    if (l < r.known)
      mxi::print("Lattice %zu: given, indexing %zu spots\n", l + 1,
                 r.indexed_of[l]);
    else
      mxi::print("Lattice %zu: indexed %zu of the %zu spots left\n", l + 1,
                 r.indexed_of[l], r.found_in[l]);
  }
  if (!r.stopped.empty())
    mxi::print("Lattice %zu: %s\n", r.found_in.size() + 1, r.stopped.c_str());
  if (r.experiments.empty()) {
    mxi::eprint("mxi index: no lattice found. Try --max-cell, or --d-min to "
                "restrict the resolution range used.\n");
    return 1;
  }
  // The lattices given keep their identifiers: the same experiments, more
  // found beside them.
  ExperimentList joint = r.experiments;
  for (std::size_t l = 0; l < known_ids.size() && l < joint.size(); ++l)
    if (!known_ids[l].empty()) {
      joint.experiments[l].identifier = known_ids[l];
      reflections.identifiers[l] = known_ids[l];
    }
  if (r.n_ambiguous > 0)
    mxi::print("%zu spots indexed by more than one lattice: %s\n",
               r.n_ambiguous,
               ambiguous == Ambiguous::Exclude
                   ? "left out, not refined against (--ambiguous closest to "
                     "give each to the nearer)"
                   : "each given to the lattice it lies nearest");
  mxi::print("\n%zu lattice%s: %zu of %zu spots indexed (%.1f%%)\n",
             joint.size(), joint.size() == 1 ? "" : "s", r.n_indexed,
             reflections.nrows,
             100.0 * static_cast<double>(r.n_indexed) /
                 static_cast<double>(reflections.nrows));
  mxi::print("Refined together, one detector: RMSD %.3f px, %.3f px, %.3f "
             "images over %zu spots\n",
             r.refined.rmsd_x, r.refined.rmsd_y, r.refined.rmsd_z,
             r.refined.n_used);
  // Each lattice's spots, as assigned globally, and its cell.
  std::vector<std::size_t> own(joint.size(), 0);
  {
    const Column &id = reflections.at("id");
    const Column &mi = reflections.at("miller_index");
    for (std::size_t i = 0; i < reflections.nrows; ++i)
      if (mi.integer(i, 0) != 0 || mi.integer(i, 1) != 0 ||
          mi.integer(i, 2) != 0)
        ++own[static_cast<std::size_t>(id.integer(i))];
  }
  std::vector<json::Value> t_lattice, t_spots, t_cell, t_scatter;
  for (std::size_t l = 0; l < joint.size(); ++l) {
    const UnitCell c = joint[l].crystal->cell();
    const double scatter = l < r.scatter.size() ? r.scatter[l] : 0.0;
    mxi::print("  lattice %zu: %zu spots; %.3f %.3f %.3f A, %.3f %.3f %.3f "
               "deg; scatter %.5f 1/A\n",
               l + 1, own[l], c.a, c.b, c.c, c.alpha, c.beta, c.gamma, scatter);
    t_lattice.push_back(json::Value(static_cast<std::int64_t>(l + 1)));
    t_spots.push_back(json::Value(static_cast<std::int64_t>(own[l])));
    t_cell.push_back(cell_json(c));
    t_scatter.push_back(json::Value(scatter));
  }
  say_geometry("refined together", geometry_figures(sweep[0]),
               geometry_figures(joint[0]));
  summary.set("reflections",
              json::Value(static_cast<std::int64_t>(reflections.nrows)));
  summary.set("indexed", json::Value(static_cast<std::int64_t>(r.n_indexed)));
  summary.set("lattices", json::Value(static_cast<std::int64_t>(joint.size())));
  summary.set("ambiguous",
              json::Value(static_cast<std::int64_t>(r.n_ambiguous)));
  summary.set("rmsd_px_px_images",
              json::Value(json::Array{json::Value(r.refined.rmsd_x),
                                      json::Value(r.refined.rmsd_y),
                                      json::Value(r.refined.rmsd_z)}));
  summary.set("geometry_given", to_json(geometry_figures(sweep[0])));
  summary.set("geometry", to_json(geometry_figures(joint[0])));
  summary.table("each_lattice", {"lattice", "spots", "cell", "scatter"},
                {t_lattice, t_spots, t_cell, t_scatter});
  add_reciprocal_columns(joint, reflections);
  update_predictions(joint, reflections);
  // The sweep's own experiment carried through, its lattices after it.
  const ExperimentList written =
      keep_sweeps
          ? add_sweeps(carried != nullptr ? *carried : sweep, joint,
                       std::vector<std::size_t>(joint.size(), 0), &reflections)
          : joint;
  const json::Value document = experiments_to_json(written);
  const json::Value summary_document = summary.document();
  rflx::write_outputs(out, &document, &reflections, "mxi_index",
                      &summary_document);
  mxi::print("Wrote %s\n", rflx::describe(out).c_str());
  return 0;
}

} // namespace

int run_index(int argc, char **argv);

// --no-joint: each sweep indexed on its own, as dials.index joint=false -- a
// basis search, refinement and lattices of its own -- then the lists and tables
// joined, one crystal or more a sweep (Graeme: many crystals, as in the
// COWS_PIGS_PEOPLE tutorial, which share no matrix). A sweep that will not
// index is carried without a crystal, its spots unindexed, the others going on.
// Each sweep run through this program again, on files of its own, as
// mxi_integrate runs several.
std::int32_t index_apart(const Arguments &args,
                         const std::set<std::string> &takes_value) {
  const rflx::Outputs outputs = rflx::outputs(args, "indexed");
  const std::string base = outputs.rflx.empty() ? outputs.refl : outputs.rflx;
  const json::Value document = read_experiment_document(args.positional[0]);
  const json::Array &experiments = document["experiment"].as_array();
  const std::size_t n = experiments.size();
  {
    std::set<std::pair<std::int64_t, std::int64_t>> seen;
    for (const json::Value &e : experiments) {
      const auto key = std::make_pair(
          e["imageset"].is_number()
              ? static_cast<std::int64_t>(e["imageset"].as_number())
              : -1,
          e["scan"].is_number()
              ? static_cast<std::int64_t>(e["scan"].as_number())
              : -1);
      if (!seen.insert(key).second) {
        mxi::eprint("mxi index: --no-joint wants a list of sweeps, one "
                    "experiment each, as imported; these share a sweep\n");
        return 2;
      }
    }
  }
  const Table strong = read_reflections(args.positional[1]);
  if (!strong.has("id")) {
    mxi::eprint("mxi index: %s has no id column\n", args.positional[1].c_str());
    return 1;
  }
  std::vector<std::string> made;
  const auto tidy = [&] {
    for (const std::string &f : made)
      std::remove(f.c_str());
  };
  const auto run = [](std::vector<std::string> words) {
    std::vector<char *> argv;
    for (std::string &w : words)
      argv.push_back(w.data());
    argv.push_back(nullptr);
    return run_index(static_cast<std::int32_t>(words.size()), argv.data());
  };
  mxi::print("Indexing %zu sweeps apart (--no-joint), each its own crystal\n",
             n);
  std::vector<json::Value> lists;
  std::vector<Table> tables;
  std::size_t failed = 0;
  const Column &id = strong.at("id");
  for (std::size_t i = 0; i < n; ++i) {
    const std::string stem = base + ".sweep" + std::to_string(i);
    const std::string in_expt = stem + ".in.expt", in_refl = stem + ".in.refl",
                      got = stem + ".rflx";
    made.insert(made.end(), {in_expt, in_refl, got});
    json::dump_file(in_expt, slice_experiment_list(document, i));
    std::vector<std::size_t> rows;
    for (std::size_t r = 0; r < strong.nrows; ++r)
      if (id.integer(r) == static_cast<std::int64_t>(i))
        rows.push_back(r);
    Table part = select_rows_with_shoeboxes(strong, rows);
    for (std::int64_t &x : part.modify_int_column("id", "int", 1).ints)
      x = 0;
    part.identifiers.clear();
    if (experiments[i]["identifier"].is_string())
      part.identifiers[0] = experiments[i]["identifier"].as_string();
    write_reflections(in_refl, part);
    std::vector<std::string> words = {"mxi index", in_expt, in_refl};
    for (const auto &[flag, value] : args.options) {
      if (flag == "-o" || flag == "--output-expt" || flag == "--output-refl" ||
          flag == "--no-joint")
        continue;
      pass_on(words, flag, value, takes_value);
    }
    words.insert(words.end(), {"-o", got});
    mxi::print("\n=== Sweep %zu of %zu: experiment %zu ===\n", i + 1, n, i);
    mxi::flush();
    if (run(words) == 0) {
      lists.push_back(*rflx::read_experiments(got));
      tables.push_back(read_reflections(got));
    } else {
      ++failed;
      mxi::print("Sweep %zu: not indexed -- carried without a crystal, its "
                 "spots unindexed\n",
                 i);
      lists.push_back(read_experiment_document(in_expt));
      tables.push_back(std::move(part));
    }
  }
  // Joined: each table's ids moved past the experiments before it.
  std::size_t offset = 0;
  for (std::size_t k = 0; k < tables.size(); ++k) {
    for (std::int64_t &x : tables[k].modify_int_column("id", "int", 1).ints)
      if (x >= 0)
        x += static_cast<std::int64_t>(offset);
    offset += lists[k]["experiment"].as_array().size();
  }
  // Joined, each sweep keeping its own beam and detector even where their
  // values agree: these are different crystals (--no-joint), mounted and
  // collected apart, and a beam merged because two headers agree is refined as
  // one for all of them -- 14 of Graeme's 16 data sets came out sharing one
  // beam, refined jointly, each worse than processed alone (17 October). The
  // goniometer, which nothing refines, shared as before.
  json::Value joined_expt = join_experiment_lists(lists);
  share_identical(&joined_expt, "goniometer");
  Table joined = concat_rows_with_shoeboxes(tables);
  joined.identifiers.clear();
  const json::Array &all = joined_expt["experiment"].as_array();
  std::size_t crystals = 0;
  for (std::size_t k = 0; k < all.size(); ++k) {
    if (all[k]["identifier"].is_string())
      joined.identifiers[k] = all[k]["identifier"].as_string();
    if (all[k]["crystal"].is_number())
      ++crystals;
  }
  Summary step("mxi_index", args.positional[0]);
  step.set("apart", json::Value(std::int64_t{1}));
  step.set("sweeps", json::Value(static_cast<std::int64_t>(n)));
  step.set("lattices", json::Value(static_cast<std::int64_t>(crystals)));
  step.set("not_indexed", json::Value(static_cast<std::int64_t>(failed)));
  const json::Value summary_document = step.document();
  rflx::write_outputs(outputs, &joined_expt, &joined, "mxi_index",
                      &summary_document);
  tidy();
  mxi::print("\n%zu sweeps indexed apart: %zu lattices, %zu sweep%s not "
             "indexed\n",
             n, crystals, failed, failed == 1 ? "" : "s");
  return failed == n ? 1 : 0;
}

int run_index(int argc, char **argv) {
  const std::set<std::string> known = {"--d-min",
                                       "--max-cell",
                                       "--grid",
                                       "--known-cell",
                                       "--known-space-group",
                                       "--space-group",
                                       "--real-space-grid",
                                       "--grid-step",
                                       "--tolerance",
                                       "--candidates",
                                       "-o",
                                       "--output-expt",
                                       "--output-refl",
                                       "--quiet",
                                       "--verbose",
                                       "--macrocycles",
                                       "--all-reflections",
                                       "--timing",
                                       "--shared-crystal",
                                       "--max-lattices",
                                       "--min-lattice-spots",
                                       "--ambiguous",
                                       "--ambiguity-sigma",
                                       "--keep-sweeps",
                                       "--no-keep-sweeps",
                                       "--no-joint"};
  const std::set<std::string> takes_value = {"--d-min",
                                             "--max-cell",
                                             "--known-cell",
                                             "--known-space-group",
                                             "--space-group",
                                             "--grid-step",
                                             "--grid",
                                             "--tolerance",
                                             "--candidates",
                                             "-o",
                                             "--output-expt",
                                             "--output-refl",
                                             "--macrocycles",
                                             "--max-lattices",
                                             "--min-lattice-spots",
                                             "--ambiguous",
                                             "--ambiguity-sigma"};
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  // --no-joint, several sweeps: each indexed on its own. After the pair is
  // made, so that one .rflx given asks it too.
  if (args.has("--no-joint") && args.positional.size() == 2) {
    const json::Value list = read_experiment_document(args.positional[0]);
    if (list["experiment"].as_array().size() > 1)
      return index_apart(args, takes_value);
  }
  if (args.help) {
    usage();
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi index: %s\n", args.error.c_str());
    return 2;
  }
  if (args.positional.size() != 2) {
    mxi::eprint("mxi index: expected an .expt and a .refl, got %zu file "
                "arguments\n",
                args.positional.size());
    usage();
    return 2;
  }

  IndexOptions options;
  // The search's diagnostics -- candidate vectors, the fit at each tolerance,
  // the cell before and after reduction -- are for whoever is working on the
  // indexer, and were printed by default. The result is what a user reads.
  options.verbose = args.has("--verbose");
  set_verbose(options.verbose);
  options.d_min = args.number("--d-min", 0.0);
  options.max_cell = args.number("--max-cell", 0.0);
  // The space group the crystal is known to have (graeme-winter/mxi#2):
  // --space-group, or --known-space-group, its older name, which took only
  // the group's centring, for --known-cell; a lattice letter alone, as that
  // allowed, still names only the centring.
  if (args.has("--space-group") && args.has("--known-space-group") &&
      args.value("--space-group", "") !=
          args.value("--known-space-group", "")) {
    mxi::eprint("mxi index: --space-group %s and --known-space-group %s: one "
                "group, by either name\n",
                args.value("--space-group", "").c_str(),
                args.value("--known-space-group", "").c_str());
    return 2;
  }
  const std::string group_name = args.has("--space-group")
                                     ? args.value("--space-group", "")
                                     : args.value("--known-space-group", "");
  char centring = 'P';
  if (group_name.size() == 1) {
    centring = static_cast<char>(
        std::toupper(static_cast<unsigned char>(group_name[0])));
    if (std::string("PIFCABR").find(centring) == std::string::npos) {
      mxi::eprint("mxi index: %s: not a space group or a lattice's letter, "
                  "P, I, F, C, A, B or R\n",
                  group_name.c_str());
      return 2;
    }
  } else if (!group_name.empty()) {
    SpaceGroup group;
    try {
      group = SpaceGroup::from_name(group_name);
    } catch (const std::exception &e) {
      mxi::eprint("mxi index: %s\n", e.what());
      return 2;
    }
    if (!group.reference_setting()) {
      mxi::eprint(
          "mxi index: %s is not its group's reference setting, %s: "
          "give the group as the International Tables do, and the cell in that "
          "setting\n",
          group_name.c_str(),
          SpaceGroup::from_name(std::to_string(group.number())).name().c_str());
      return 2;
    }
    centring = centring_of_hall(group.hall());
    if (centring == 'H')
      centring = 'R';
    if (group.number() > 1) {
      options.space_group = group;
      mxi::print("Space group %s: the crystal indexed in its setting and "
                 "refined constrained to it\n",
                 group.name().c_str());
    }
  }
  // A known cell to choose the basis by (dials.index unit_cell=): a,b,c,
  // alpha,beta,gamma, in the setting of the space group's centring.
  if (args.has("--known-cell")) {
    KnownCell known;
    double v[6];
    if (std::sscanf(args.value("--known-cell", "").c_str(),
                    "%lf,%lf,%lf,%lf,%lf,%lf", &v[0], &v[1], &v[2], &v[3],
                    &v[4], &v[5]) != 6) {
      mxi::eprint("mxi index: --known-cell is a,b,c,alpha,beta,gamma, "
                  "not '%s'\n",
                  args.value("--known-cell", "").c_str());
      return 2;
    }
    known.cell = {v[0], v[1], v[2], v[3], v[4], v[5]};
    known.centring = centring;
    // The cell must have the group's form, or no setting of the group can
    // match it: a cubic group and 78, 78, 80 A said, not searched for.
    if (options.space_group) {
      Crystal as_given;
      const UnitCell &u = known.cell;
      const double d = std::numbers::pi / 180.0;
      const double cg = std::cos(u.gamma * d), sg = std::sin(u.gamma * d);
      const double cy =
          (std::cos(u.alpha * d) - std::cos(u.beta * d) * cg) / sg;
      as_given = Crystal::from_real_space(
          Vec3{u.a, 0.0, 0.0}, Vec3{u.b * cg, u.b * sg, 0.0},
          Vec3{u.c * std::cos(u.beta * d), u.c * cy,
               u.c * std::sqrt(std::fmax(
                         0.0,
                         1.0 - std::pow(std::cos(u.beta * d), 2) - cy * cy))});
      Crystal regular = as_given;
      regularise_cell(regular, *options.space_group);
      const UnitCell r = regular.cell();
      const double edge =
          std::max({std::fabs(r.a / u.a - 1.0), std::fabs(r.b / u.b - 1.0),
                    std::fabs(r.c / u.c - 1.0)});
      const double angle =
          std::max({std::fabs(r.alpha - u.alpha), std::fabs(r.beta - u.beta),
                    std::fabs(r.gamma - u.gamma)});
      if (edge > 1e-3 || angle > 0.1) {
        mxi::eprint("mxi index: --known-cell %s does not have the form of %s, "
                    "which would make it %.3f %.3f %.3f A, %.3f %.3f %.3f "
                    "deg\n",
                    args.value("--known-cell", "").c_str(),
                    options.space_group->name().c_str(), r.a, r.b, r.c, r.alpha,
                    r.beta, r.gamma);
        return 2;
      }
    }
    const UnitCell reduced = reduced_primitive(known);
    mxi::print("Known cell: %.3f %.3f %.3f A, %.3f %.3f %.3f deg (%c); "
               "reduced primitive %.3f %.3f %.3f A, %.3f %.3f %.3f deg; the "
               "basis chosen from those matching it within %.0f per cent and "
               "%.0f deg\n",
               v[0], v[1], v[2], v[3], v[4], v[5], known.centring, reduced.a,
               reduced.b, reduced.c, reduced.alpha, reduced.beta, reduced.gamma,
               known.length_tolerance * 100.0, known.angle_tolerance);
    options.known_cell = known;
  }
  // The real-space grid search (Gildea et al. 2014): the known cell's lengths
  // leave only directions to search, so it needs the known cell.
  if (args.has("--real-space-grid")) {
    if (!options.known_cell) {
      mxi::eprint("mxi index: --real-space-grid searches for the "
                  "directions of a known cell's edges: it needs "
                  "--known-cell\n");
      return 2;
    }
    options.real_space_grid = true;
    options.grid_step = args.number("--grid-step", options.grid_step);
    mxi::print("Real-space grid search for the basis vectors, directions %.2f "
               "deg apart over a hemisphere, the best %zu kept\n",
               options.grid_step, options.grid_keep);
  }
  options.grid = static_cast<std::size_t>(args.number("--grid", 0));
  options.tolerance = args.number("--tolerance", 0.3);
  options.n_candidates =
      static_cast<std::size_t>(args.number("--candidates", 30));
  options.macrocycles =
      static_cast<std::int32_t>(args.number("--macrocycles", 3));
  options.split_sweeps = !args.has("--shared-crystal");
  options.refine_on_strong = !args.has("--all-reflections");
  const rflx::Outputs out = rflx::outputs(args, "indexed");

  try {
    const double t_run_start = Timing::now();
    ExperimentList experiments = read_experiments(args.positional[0]);
    Table reflections = read_reflections(args.positional[1]);
    // As given, for --keep-sweeps: each carried through crystal-less.
    const ExperimentList given = experiments;
    // Each sweep given carried through, its unindexed spots its own: the
    // default (Graeme), --no-keep-sweeps the lattices alone, as before.
    const bool keep_sweeps = !args.has("--no-keep-sweeps");
    const double t_read_seconds = Timing::now() - t_run_start;
    // This step of the processing's summary, after its input's.
    Summary summary("mxi_index", args.positional[0]);
    mxi::print("Indexing %zu reflections from %zu experiment%s\n",
               reflections.nrows, experiments.size(),
               experiments.size() == 1 ? "" : "s");
    for (const std::string &d : reflections.dropped()) {
      mxi::eprint("mxi index: not read: %s\n", d.c_str());
    }

    // Before indexing, because these are observations expressed through the
    // detector model and dials.find_spots writes them from the model as
    // imported. Computing them from the model indexing has just refined would
    // be a difference from DIALS dressed up as a correction -- and DIALS never
    // recomputes them either, which is exactly why xyzobs.mm.value must not be
    // used as a join key between two runs.
    add_observed_columns(experiments, reflections);

    const std::int32_t max_lattices =
        static_cast<std::int32_t>(args.number("--max-lattices", 1));
    const std::string ambiguous = args.value("--ambiguous", "exclude");
    if (ambiguous != "exclude" && ambiguous != "closest") {
      mxi::eprint("mxi index: --ambiguous is exclude or closest, not '%s'\n",
                  ambiguous.c_str());
      return 2;
    }
    // Lattices given -- found before, refined since -- and more asked for: a
    // lattice missed at first looked for again among the spots they leave,
    // with the geometry they refined (docs/multi-lattice.md). The sweep's own
    // experiment, if the list carries it, carried again.
    {
      const Lattices views = lattices_of(experiments);
      if (!views.list.empty()) {
        if (max_lattices <= static_cast<std::int32_t>(views.list.size())) {
          mxi::eprint("mxi index: the list has %zu lattice%s already: "
                      "--max-lattices more than that to look for more\n",
                      views.list.size(), views.list.size() == 1 ? "" : "s");
          return 2;
        }
        std::vector<std::size_t> sweeps_of;
        for (std::size_t i = 0; i < experiments.size(); ++i)
          sweeps_of.push_back(experiments.sweep(i));
        std::sort(sweeps_of.begin(), sweeps_of.end());
        if (std::unique(sweeps_of.begin(), sweeps_of.end()) !=
            sweeps_of.begin() + 1) {
          mxi::eprint("mxi index: lattices looked for again in one "
                      "sweep at a time, not several\n");
          return 2;
        }
        const auto one_of = [&](std::size_t at) {
          ExperimentList one;
          one.experiments.push_back(experiments[at]);
          one.experiments[0].crystal.reset();
          one.image_template = experiments.image_template;
          if (experiments.source.is_object())
            one.source = slice_experiment_list(experiments.source, at);
          return one;
        };
        const ExperimentList geometry = one_of(views.position[0]);
        std::vector<Crystal> known;
        std::vector<std::string> known_ids;
        for (const Experiment &x : views.list.experiments) {
          known.push_back(*x.crystal);
          known_ids.push_back(x.identifier);
        }
        mxi::print("Looking again for lattices, %zu given, with the geometry "
                   "they refined\n",
                   known.size());
        // Every spot the one sweep's, for the search; numbered again as the
        // lattices are found.
        std::fill(reflections.modify_int_column("id", "int", 1).ints.begin(),
                  reflections.modify_int_column("id", "int", 1).ints.end(), 0);
        reflections.identifiers.clear();
        // The sweep's own experiment as given, its identifier with it.
        const ExperimentList carried =
            views.any_crystal_less() ? one_of(views.crystal_less[0]) : geometry;
        return report_lattices(
            geometry, reflections, options, max_lattices,
            static_cast<std::size_t>(args.number("--min-lattice-spots", 50)),
            ambiguous == "closest" ? Ambiguous::Closest : Ambiguous::Exclude,
            args.number("--ambiguity-sigma", 3.0),
            keep_sweeps || views.any_crystal_less(), out, summary, known,
            known_ids, &carried);
      }
    }
    if (max_lattices > 1)
      return report_lattices(
          experiments, reflections, options, max_lattices,
          static_cast<std::size_t>(args.number("--min-lattice-spots", 50)),
          ambiguous == "closest" ? Ambiguous::Closest : Ambiguous::Exclude,
          args.number("--ambiguity-sigma", 3.0), keep_sweeps, out, summary);

    const IndexResult result = index(experiments, reflections, options);
    // The search's terms whether it succeeds or not: they are what a failure
    // is diagnosed by.
    if (result.max_cell > 0.0) {
      mxi::print("Searched to %.2f A, maximum cell %.1f A\n", result.d_min,
                 result.max_cell);
      detail("  FFT grid %zu^3\n", result.grid);
    }
    // The solutions the basis search weighed, as dials.index's table.
    if (!result.considered.empty()) {
      mxi::print("\nCandidate solutions, the most indexing first\n");
      mxi::print("  %8s %8s %8s %8s %8s %8s %10s %9s %8s\n", "a", "b", "c",
                 "alpha", "beta", "gamma", "volume", "indexed", "");
      for (const BasisCandidate &b : result.considered)
        mxi::print(
            "  %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %10.0f %8.1f%% %8s\n",
            b.cell.a, b.cell.b, b.cell.c, b.cell.alpha, b.cell.beta,
            b.cell.gamma, b.volume,
            100.0 * static_cast<double>(b.indexed) /
                static_cast<double>(std::max<std::size_t>(result.n_total, 1)),
            b.chosen ? "chosen" : "");
    }
    if (result.n_indexed == 0) {
      if (result.symmetry_refused)
        mxi::eprint("mxi index: the lattice found, %.3f %.3f %.3f A, %.3f "
                    "%.3f %.3f deg reduced, has not the symmetry of %s within "
                    "%.0f deg: check the group, or index without it.\n",
                    result.reduced_cell.a, result.reduced_cell.b,
                    result.reduced_cell.c, result.reduced_cell.alpha,
                    result.reduced_cell.beta, result.reduced_cell.gamma,
                    options.space_group->name().c_str(),
                    options.space_group_max_delta);
      else if (options.known_cell && result.known_cell_share == 0.0)
        mxi::eprint("mxi index: no candidate basis matches --known-cell "
                    "(within 10 per cent and 5 deg): check the cell and "
                    "--space-group, or index without it.\n");
      else
        mxi::eprint("mxi index: no lattice found. Try --max-cell, or --d-min "
                    "to restrict the resolution range used.\n");
      return 1;
    }

    // Each macrocycle: refine on the strong reflections, index everything
    // again. The RMSDs are the refinement's, in pixels and images, which is
    // what DIALS reports and what to set beside it; the index RMSD, which has
    // no unit, is how far fractional Miller indices sit from integers. It was
    // printed as "rmsd 0.0292" with nothing to say which it was.
    if (!result.cycles.empty()) {
      mxi::print("\n  %5s %10s %8s %8s %8s %8s %8s %8s\n", "cycle",
                 "refined on", "rejected", "indexed", "RMSD x", "RMSD y",
                 "RMSD z", "index");
      mxi::print("  %5s %10s %8s %8s %8s %8s %8s %8s\n", "", "", "", "", "(px)",
                 "(px)", "(images)", "RMSD");
      for (std::size_t c = 0; c < result.cycles.size(); ++c) {
        const IndexCycle &k = result.cycles[c];
        mxi::print("  %5zu %10zu %8zu %8zu %8.3f %8.3f %8.3f %8.4f%s\n", c + 1,
                   k.refined_on, k.rejected, k.indexed, k.rmsd_x, k.rmsd_y,
                   k.rmsd_z, k.rmsd_index,
                   k.per_sweep ? "  each sweep's crystal apart" : "");
      }
      mxi::print("\n");
    }
    const UnitCell cell = result.crystal.cell();
    mxi::print("Indexed %zu of %zu reflections (%.1f%%)\n", result.n_indexed,
               result.n_total, 100.0 * result.fraction_indexed());
    // A known cell the data's own lattice is not: its bases indexed under half
    // what the best basis did. Said, not chosen in silence -- a wrong cell
    // still finds some spurious triple near it.
    if (options.known_cell && result.known_cell_share < 0.5)
      mxi::print("WARNING: the bases matching --known-cell index %.0f per cent "
                 "of what the best basis does: the crystal's lattice is "
                 "probably not that cell\n",
                 100.0 * result.known_cell_share);
    // The group's setting: from which reduced cell, by which change of
    // basis, and how far that cell was from the group's form before it was
    // given it -- a large one is a lattice of lower symmetry made to fit.
    if (result.setting) {
      const GroupSetting &g = *result.setting;
      mxi::print("In %s: the reduced cell %.3f %.3f %.3f A, %.3f %.3f %.3f "
                 "deg taken to it by %s; its cell then %.2f per cent from the "
                 "group's form\n",
                 g.group.name().c_str(), result.reduced_cell.a,
                 result.reduced_cell.b, result.reduced_cell.c,
                 result.reduced_cell.alpha, result.reduced_cell.beta,
                 result.reduced_cell.gamma, g.cb_text.c_str(),
                 100.0 * g.misfit);
      if (options.known_cell && g.from_known > 0.05)
        mxi::print("WARNING: the cell in %s's setting is %.1f per cent from "
                   "--known-cell\n",
                   g.group.name().c_str(), 100.0 * g.from_known);
    }
    mxi::print("Unit cell: %.3f %.3f %.3f A, %.3f %.3f %.3f deg; volume "
               "%.0f A^3%s%s\n",
               cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma,
               cell.volume(), result.setting ? "; space group " : "",
               result.setting ? result.setting->group.name().c_str() : "");
    say_geometry("after indexing", geometry_figures(given[0]),
                 geometry_figures(experiments[0]));
    // Each sweep's, when the last cycle refined them apart.
    if (!result.cycles.empty() && result.cycles.back().per_sweep)
      for (std::size_t i = 0; i < experiments.size(); ++i) {
        const UnitCell c = experiments[i].crystal->cell();
        mxi::print("  sweep %zu: %.3f %.3f %.3f A, %.3f %.3f %.3f deg\n", i,
                   c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
      }

    set_indexed_flags(reflections);
    add_reciprocal_columns(experiments, reflections);
    update_predictions(experiments, reflections);
    const double t_write_start = Timing::now();
    // Each sweep's own experiment carried through, its lattice after it
    // (docs/multi-lattice.md, stage 2): each sweep here its own lattice.
    std::vector<std::size_t> each_its_own(experiments.size());
    for (std::size_t k = 0; k < experiments.size(); ++k)
      each_its_own[k] = k;
    const ExperimentList written =
        keep_sweeps ? add_sweeps(given, experiments, each_its_own, &reflections)
                    : experiments;
    const json::Value document = experiments_to_json(written);
    // The summary: the search, the solutions weighed, the cycles, the result.
    summary.set("reflections",
                json::Value(static_cast<std::int64_t>(result.n_total)));
    summary.set("indexed",
                json::Value(static_cast<std::int64_t>(result.n_indexed)));
    summary.set("indexed_fraction", json::Value(result.fraction_indexed()));
    summary.set("d_min", json::Value(result.d_min));
    summary.set("max_cell", json::Value(result.max_cell));
    summary.set("cell", cell_json(cell));
    if (result.setting) {
      summary.set("space_group", json::Value(result.setting->group.name()));
      summary.set("change_of_basis", json::Value(result.setting->cb_text));
      summary.set("reduced_cell", cell_json(result.reduced_cell));
    }
    summary.set("volume", json::Value(cell.volume()));
    summary.set("geometry_given", to_json(geometry_figures(given[0])));
    summary.set("geometry", to_json(geometry_figures(experiments[0])));
    {
      std::vector<json::Value> c_cell, c_volume, c_indexed, c_chosen;
      for (const BasisCandidate &b : result.considered) {
        c_cell.push_back(cell_json(b.cell));
        c_volume.push_back(json::Value(b.volume));
        c_indexed.push_back(json::Value(static_cast<std::int64_t>(b.indexed)));
        c_chosen.push_back(
            json::Value(b.chosen ? std::int64_t{1} : std::int64_t{0}));
      }
      summary.table("candidates", {"cell", "volume", "indexed", "chosen"},
                    {c_cell, c_volume, c_indexed, c_chosen});
      std::vector<json::Value> k_cycle, k_on, k_rej, k_ind, k_x, k_y, k_z;
      for (std::size_t c = 0; c < result.cycles.size(); ++c) {
        const IndexCycle &k = result.cycles[c];
        k_cycle.push_back(json::Value(static_cast<std::int64_t>(c + 1)));
        k_on.push_back(json::Value(static_cast<std::int64_t>(k.refined_on)));
        k_rej.push_back(json::Value(static_cast<std::int64_t>(k.rejected)));
        k_ind.push_back(json::Value(static_cast<std::int64_t>(k.indexed)));
        k_x.push_back(json::Value(k.rmsd_x));
        k_y.push_back(json::Value(k.rmsd_y));
        k_z.push_back(json::Value(k.rmsd_z));
      }
      summary.table("cycles",
                    {"cycle", "refined_on", "rejected", "indexed", "rmsd_x_px",
                     "rmsd_y_px", "rmsd_z_images"},
                    {k_cycle, k_on, k_rej, k_ind, k_x, k_y, k_z});
    }
    const json::Value summary_document = summary.document();
    rflx::write_outputs(out, &document, &reflections, "mxi_index",
                        &summary_document);
    const double t_write_seconds = Timing::now() - t_write_start;
    mxi::print("Wrote %s\n", rflx::describe(out).c_str());

    if (args.has("--timing")) {
      const IndexTiming &t = result.timing;
      Timing timing(true, t_run_start);
      timing.add("reading", t_read_seconds);
      timing.add("indexing", t.total);
      timing.add("reciprocal points", t.reciprocal_points, 1);
      timing.add("max cell", t.max_cell, 1);
      timing.add("candidate vectors", t.candidate_vectors, 1);
      timing.add("the transform", t.fft, 2);
      timing.add("the peak search", t.peak_search, 2);
      timing.add("the rest of it", t.candidate_vectors - t.fft - t.peak_search,
                 2);
      timing.add("choose basis", t.choose_basis, 1);
      timing.add("fit and reduce", t.fit_and_reduce, 1);
      timing.add("macrocycles", t.macrocycles, 1);
      timing.add("copy and select", t.subset_copy, 2);
      timing.add("refinement", t.refine, 2);
      timing.add("the jacobian", g_jacobian_seconds, 3);
      timing.add("the normal equations", g_normal_seconds, 3);
      timing.add("reassignment", t.reassign, 2);
      timing.add("writing", t_write_seconds);
      timing.note(std::to_string(t.triples_scored) + " triples scored, " +
                  std::to_string(t.triples_skipped) + " skipped as degenerate");
      timing.report(mxi::Stream::out);
    }
    return 0;
  } catch (const std::exception &e) {
    mxi::eprint("mxi index: %s\n", e.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (index) -- apps/mxi.cc.
int mxi_index_main(int argc, char **argv) {
  // Mirrored to mxi_index.log in the working directory, as DIALS writes
  // dials.<program>.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_index.log");
  return mxi::run_index(argc, argv);
}

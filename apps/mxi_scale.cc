// mxi scale: put every observation of one sweep on one scale, refine an error
// model, and report merging statistics. The physical model of Beilsten-Edmands
// et al. (2020), with B-splines for the scale and decay; see
// docs/scaling.md.

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <set>
#include <string>

#include "args.hh"
#include "expt.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "parallel.hh"
#include "processing.hh"
#include "refl.hh"
#include "resolution.hh"
#include "rflx.hh"
#include "scale.hh"
#include "symmetry.hh"
#include "timing.hh"
#include "two_theta.hh"
#include "views.hh"

namespace mxi {

namespace {

void usage() {
  mxi::print(
      "usage: mxi scale [options] SYMMETRIZED.rflx | EXPT REFL\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "  --space-group NAME  the space group, \"I 2 3\" or \"197\"; default "
      "the\n"
      "                    crystal's own\n"
      "  --change-of-basis CB   to that group's setting first, in DIALS'\n"
      "                    notation: \"b+c,a+c,a+b\" from the primitive cell "
      "of\n"
      "                    a body-centred cubic lattice\n"
      "  --d-min D         leave out reflections beyond D A; the summary then "
      "has\n"
      "                    no Suggested column\n"
      "  --exclude E:FIRST:LAST  experiment E's images FIRST to LAST left out\n"
      "                    (or E:FIRST-LAST), as dials.scale's "
      "exclude_images;\n"
      "                    as many as wanted. A sweep's crystal-less "
      "experiment\n"
      "                    stands for its lattices\n"
      "  --d-max D         leave out reflections with d above D A: a low\n"
      "                    resolution limit\n"
      "  --d-min-auto      scale everything, estimate the limit from CC half, "
      "and\n"
      "                    scale again to it, if CC half falls to the limit\n"
      "                    within the data at all\n"
      "  --cc-half-limit C   the CC half the limit is set at (0.3)\n"
      "  --anomalous       Friedel mates apart: I(+) and I(-) of an acentric\n"
      "                    reflection scaled, given their error model and\n"
      "                    rejected as outliers as separate groups, for data\n"
      "                    with a strong anomalous signal. The merging table "
      "is\n"
      "                    the same groups either way\n"
      "  --no-absorption   no absorption surface, whatever the sweep\n"
      "  --error-model-fit regression|individual\n"
      "                    by regression across intensity bins (the default),\n"
      "                    or a and b in turn, as dials.scale's default\n"
      "  --no-model-variances  each observation's variance as integrated, not\n"
      "                    built on the model's intensity (docs/scaling.md)\n"
      "  --absorption-level low|medium|high\n"
      "                    as dials.scale's: low (the default) for ~1%% "
      "relative\n"
      "                    absorption -- degree 4, restraint 5e5; medium for "
      "~5%%\n"
      "                    -- 6, 5e4; high for >25%%, long wavelengths or "
      "heavy\n"
      "                    absorbers -- 6, 5e3\n"
      "  --l-max L         the absorption surface to degree L, lmax (lmax + "
      "2)\n"
      "                    terms: 4 by default from 60 degrees (24), 6 for 48\n"
      "  --scale-restraint W  each sweep's scale tied to a constant, its own\n"
      "                    level, with weight W -- a prior of about "
      "1/sqrt(W):\n"
      "                    where the data hold the scale it is theirs, where\n"
      "                    they do not it stays level (1; 0 for none)\n"
      "  --decay-restraint W  each relative B tied to zero with weight W\n"
      "                    (0.1, dials.scale's)\n"
      "  --profile-only    profile-fitted intensities alone, not a mix with\n"
      "                    summation chosen by Rmeas\n"
      "  --shells N        resolution shells in the table (20)\n"
      "  -o PATH           where to write: one .rflx (scaled.rflx), or with a\n"
      "                    .refl the DIALS pair, its .expt at --output-expt\n"
      "  --output-expt PATH   the DIALS pair's experiment list (scaled.expt)\n"
      "  --timing          where the time goes\n");
}

} // namespace

int run_scale(int argc, char **argv) {
  const std::set<std::string> known = {
      "--anomalous",       "--absorption-level",
      "--l-max",           "--d-min-auto",
      "--cc-half-limit",   "--threads",
      "--timing",          "--space-group",
      "--change-of-basis", "--d-min",
      "--no-absorption",   "--profile-only",
      "--shells",          "-o",
      "--output-expt",     "--d-max",
      "--exclude",         "--no-model-variances",
      "--error-model-fit", "--scale-restraint",
      "--decay-restraint", "--verbose"};
  const std::set<std::string> takes_value = {
      "--error-model-fit",  "--l-max",
      "--absorption-level", "--cc-half-limit",
      "--threads",          "--space-group",
      "--change-of-basis",  "--d-min",
      "--shells",           "-o",
      "--output-expt",      "--d-max",
      "--exclude",          "--scale-restraint",
      "--decay-restraint"};
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  set_verbose(args.has("--verbose"));
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  if (args.help) {
    usage();
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi scale: %s\n", args.error.c_str());
    return 2;
  }
  const std::string level = args.value("--absorption-level", "low");
  if (level != "low" && level != "medium" && level != "high") {
    mxi::eprint("mxi scale: --absorption-level is low, medium or high, not "
                "'%s'\n",
                level.c_str());
    return 2;
  }
  if (args.has("--absorption-level") && args.has("--no-absorption")) {
    mxi::eprint("mxi scale: --absorption-level and --no-absorption "
                "contradict each other\n");
    return 2;
  }
  if (args.has("--l-max")) {
    const double l = args.number("--l-max", -1.0);
    if (!(l >= 0.0 && l <= 12.0 && l == std::floor(l))) {
      mxi::eprint(
          "mxi scale: --l-max is a whole number from 0 to 12, not '%s'\n",
          args.value("--l-max", "").c_str());
      return 2;
    }
    if (args.has("--no-absorption")) {
      mxi::eprint(
          "mxi scale: --l-max and --no-absorption contradict each other\n");
      return 2;
    }
  }
  if (args.has("--d-min") && args.has("--d-min-auto")) {
    mxi::eprint(
        "mxi scale: --d-min and --d-min-auto are two answers to one question; "
        "give one\n");
    return 2;
  }
  if (args.positional.size() != 2) {
    mxi::eprint(
        "mxi scale: expected a .rflx, or an .expt and a .refl, got %zu files\n",
        args.positional.size());
    usage();
    return 2;
  }
  Timing timing(args.has("--timing"));
  // -j/--threads: set by the parser, as for every command (args.cc).
  try {
    double mark = Timing::now();
    const auto phase = [&](const char *name) {
      const double t = Timing::now();
      timing.add(name, t - mark);
      mark = t;
    };
    // The lattices; each sweep's own crystal-less experiment carried through
    // (docs/multi-lattice.md, stage 2).
    const ExperimentList whole = read_experiments(args.positional[0]);
    Table whole_table = read_reflections(args.positional[1]);
    const Lattices views = lattices_of(whole);
    ExperimentList experiments = views.list;
    // The crystal-less rows apart, the rest moved, not copied: one table
    // held, not three (Graeme: symmetry 22 GB, scaling 26, on 36000
    // images).
    const Table crystal_less = crystal_less_rows(whole_table, views);
    Table reflections = lattice_rows(std::move(whole_table), views);
    phase("reading");
    // One sweep or several of one crystal, each scaled by a model of its own
    // sharing the merged intensities; each must have a crystal, and they
    // share the first's cell and space group, as symmetry left them.
    if (experiments.size() == 0)
      throw std::runtime_error("no experiments");
    for (std::size_t i = 0; i < experiments.size(); ++i)
      if (!experiments[i].crystal)
        throw std::runtime_error("experiment " + std::to_string(i) +
                                 " has no crystal: index it first");
    const SpaceGroup group =
        args.has("--space-group")
            ? SpaceGroup::from_name(args.value("--space-group", ""))
            : SpaceGroup::from_hall(experiments[0].crystal->space_group_hall);
    if (args.has("--change-of-basis")) {
      const std::string cb = args.value("--change-of-basis", "");
      reindex(experiments, reflections, ChangeOfBasis::parse(cb), group);
      mxi::print("Reindexed by %s\n", cb.c_str());
    } else {
      for (Experiment &e : experiments)
        e.crystal->space_group_hall = group.hall();
    }
    const UnitCell cell = experiments[0].crystal->cell();
    mxi::print("Space group %s, Laue class %s; cell %.3f %.3f %.3f A, %.3f "
               "%.3f %.3f deg\n",
               group.name().c_str(), group.laue().c_str(), cell.a, cell.b,
               cell.c, cell.alpha, cell.beta, cell.gamma);

    ScaleRunOptions options;
    options.combine = !args.has("--profile-only");
    options.absorption = !args.has("--no-absorption");
    options.lmax = static_cast<std::int32_t>(args.number("--l-max", -1.0));
    // dials.scale's absorption levels: the degree a wide sweep takes and the
    // restraint on its harmonics, sum P_lm^2.
    options.level_lmax = level == "low" ? 4 : 6;
    options.fit.absorption_restraint =
        level == "low" ? 5e5 : (level == "medium" ? 5e4 : 5e3);
    // The weak ties of the scale towards one and the relative B towards zero:
    // where the equivalents hold them they are the data's, and where they do
    // not, they stay there rather than wander (item 71).
    // 1 by default here: the weakest tie that held a 7.5 degree wedge which
    // had wandered through zero, and changed nothing measurable on full data
    // (docs/scaling.md). The library's default stays 0, unrestrained.
    options.fit.scale_restraint = args.number("--scale-restraint", 1.0);
    options.fit.decay_restraint =
        args.number("--decay-restraint", options.fit.decay_restraint);
    options.anomalous = args.has("--anomalous");
    options.model_variances = !args.has("--no-model-variances");
    {
      const std::string fit = args.value("--error-model-fit", "regression");
      if (fit != "regression" && fit != "individual")
        throw std::runtime_error(
            "--error-model-fit is regression or individual");
      options.error_model_individual = fit == "individual";
    }
    options.d_min = args.number("--d-min", 0.0);
    options.d_max = args.number("--d-max", 0.0);
    // --exclude EXP:FIRST:LAST (or EXP:FIRST-LAST), as many as wanted: an
    // experiment's images left out of scaling, as dials.scale's
    // exclude_images (Graeme, 23 October). Numbered as the file -- as mxi_show
    // lists them -- and translated to the lattices' own numbering, which
    // scaling works in; a sweep's crystal-less experiment stands for its
    // lattices, so either number may be given.
    for (const std::string &text : args.values("--exclude")) {
      std::string t = text;
      for (std::size_t c = 1; c < t.size(); ++c)
        if (t[c] == '-')
          t[c] = ':';
      std::int64_t e = -1, first = 0, last = 0;
      char extra = 0;
      if (std::sscanf(t.c_str(), "%" SCNd64 ":%" SCNd64 ":%" SCNd64 "%c", &e,
                      &first, &last, &extra) != 3 ||
          e < 0 || first > last)
        throw std::runtime_error("--exclude is EXPERIMENT:FIRST:LAST, as "
                                 "6:600:800 or 6:600-800, not '" +
                                 text + "'");
      if (static_cast<std::size_t>(e) >= whole.size())
        throw std::runtime_error("--exclude names experiment " +
                                 std::to_string(e) + "; the file has " +
                                 std::to_string(whole.size()));
      std::vector<std::size_t> named;
      for (std::size_t k = 0; k < views.position.size(); ++k) {
        const std::size_t w = views.position[k];
        if (w == static_cast<std::size_t>(e) ||
            (!whole[e].crystal && whole.sweep(w) == whole.sweep(e))) {
          options.exclude.push_back({k, first, last});
          named.push_back(w);
        }
      }
      if (named.empty())
        throw std::runtime_error("--exclude names experiment " +
                                 std::to_string(e) +
                                 ", which has no lattice to leave images of");
      std::string which;
      for (std::size_t w : named)
        which += (which.empty() ? "" : ", ") + std::to_string(w);
      const bool itself =
          named.size() == 1 && named[0] == static_cast<std::size_t>(e);
      mxi::print("Excluding images %" PRId64 " to %" PRId64
                 " of experiment %" PRId64 "%s%s\n",
                 first, last, e,
                 itself ? ""
                        : (named.size() == 1 ? ", its sweep's lattice "
                                             : ", its sweep's lattices "),
                 itself ? "" : which.c_str());
    }
    const double cc_half_limit = args.number("--cc-half-limit", 0.3);
    phase("reindexing");
    // --d-min-auto: everything scaled once, for the estimate alone, and then
    // scaled again to the limit it finds -- again rather than filtered, since
    // the outliers, the error model and the fit all depend on what is in. Only
    // if CC half comes down to the limit within the data: where it never does,
    // the estimate is just the last bin with pairs enough to fit, and a cut
    // there would drop data that are good.
    if (args.has("--d-min-auto")) {
      const ScaleRun first =
          scale_sweep(experiments, reflections, group, options);
      phase("scaling everything, for the limit");
      for (const auto &[name, seconds] : first.timing)
        timing.add(name, seconds, 1);
      const ResolutionEstimate first_res = estimate_resolution(
          cc_half_bins(first.data, first.g, *experiments[0].crystal, 50, 10,
                       0.1),
          cc_half_limit);
      phase("the limit from it");
      if (first_res.reached) {
        // To a hundredth of an angstrom, which is all the estimate is good
        // for, so that what was chosen can be said and repeated: this is what
        // --d-min with that number does, exactly.
        options.d_min = std::round(first_res.d_min_cc_half * 100.0) / 100.0;
        mxi::print(
            "\n--d-min-auto: CC half falls to %.2f at %.2f A with everything "
            "scaled; scaling again, as --d-min %.2f would\n",
            cc_half_limit, first_res.d_min_cc_half, options.d_min);
      } else {
        mxi::print(
            "\n--d-min-auto: CC half stays above %.2f to the edge of the data; "
            "no limit applied\n",
            cc_half_limit);
      }
    }
    const ScaleRun run = scale_sweep(experiments, reflections, group, options);
    phase("scaling");
    for (const auto &[name, seconds] : run.timing)
      timing.add(name, seconds, 1);
    const ScaleData &data = run.data;
    if (data.size() == 0)
      throw std::runtime_error("no observations fit to scale");

    const ScaleModelShape &shape = run.model.shape();
    mxi::print("\n%zu observations of %zu reflections, of %zu rows\n",
               data.size(), data.unique.size(), reflections.nrows);
    if (data.partials_combined > 0)
      mxi::print("%zu pieces of reflections split by integration combined "
                 "with the others of their reflection\n",
                 data.partials_combined);
    if (data.overloaded_left_out > 0)
      mxi::print("%zu reflections left out with a count above the trusted "
                 "range in the foreground, as dials.scale leaves them\n",
                 data.overloaded_left_out);
    if (run.model.sweeps() == 1)
      mxi::print("Scaling model: %zu scale, %zu decay and %zu absorption "
                 "parameters, %zu in "
                 "all; fitted on %zu observations\n",
                 shape.scale_points, shape.decay_points,
                 harmonic_count(shape.lmax), run.model.size(), run.fitted_on);
    else
      mxi::print(
          "Scaling model: %zu experiments, a model each, %zu parameters in "
          "all; fitted on %zu observations\n",
          run.model.sweeps(), run.model.size(), run.fitted_on);
    {
      std::size_t harmonics = 0;
      for (std::size_t w = 0; w < run.model.sweeps(); ++w)
        harmonics += harmonic_count(run.model.shape(w).lmax);
      if (harmonics > 0)
        mxi::print("  absorption level %s: degree %d, each harmonic "
                   "restrained by %g\n",
                   level.c_str(), run.model.shape(0).lmax,
                   options.fit.absorption_restraint);
    }
    if (options.anomalous && group.centrosymmetric())
      mxi::print("--anomalous changes nothing here: %s is centrosymmetric, "
                 "every reflection centric, I(+) and I(-) one reflection\n",
                 group.name().c_str());
    else if (!data.pair.empty())
      mxi::print(
          "Friedel mates kept apart (--anomalous): %zu groups scaled, from %zu "
          "symmetry-unique reflections\n",
          data.unique.size(), data.pair_unique.size());
    for (std::size_t k = 0; k < run.fits.size(); ++k)
      mxi::print("  fit %zu: %d steps, target %.6g to %.6g%s\n", k + 1,
                 run.fits[k].iterations, run.fits[k].target_start,
                 run.fits[k].target_end,
                 run.fits[k].converged ? "" : ", not converged");
    // Each sweep's scale and relative B: for several, side by side, which is
    // where their relative scales show.
    for (std::size_t w = 0; w < run.model.sweeps(); ++w) {
      const ScaleModelShape &own = run.model.shape(w);
      double cmin = HUGE_VAL, cmax = 0.0, bmin = HUGE_VAL, bmax = -HUGE_VAL;
      for (std::size_t i = 0; i < own.scale_points; ++i) {
        const double c = run.model.parameters[run.model.first_scale(w) + i];
        cmin = std::fmin(cmin, c);
        cmax = std::fmax(cmax, c);
      }
      for (std::size_t i = 0; i < own.decay_points; ++i) {
        const double b = run.model.parameters[run.model.first_decay(w) + i];
        bmin = std::fmin(bmin, b);
        bmax = std::fmax(bmax, b);
      }
      if (run.model.sweeps() > 1)
        mxi::print("  experiment %zu: %zu scale, %zu decay, %zu absorption "
                   "parameters;",
                   w, own.scale_points, own.decay_points,
                   harmonic_count(own.lmax));
      mxi::print("  scale %.4f to %.4f", cmin, cmax);
      if (own.decay_points > 0)
        mxi::print("; relative B %.3f to %.3f A^2", bmin, bmax);
      mxi::print("\n");
      // A scale at or below zero is no scale: the fit went where the data did
      // not hold it, and every intensity it touches is meaningless. Said, not
      // written as a result in silence (item 71).
      if (cmin <= 0.0)
        mxi::print("  WARNING: experiment %zu's scale reaches %.4f -- at or "
                   "below zero, which no scale can be; the fit is not to be "
                   "trusted (try a stronger --scale-restraint)\n",
                   w, cmin);
    }
    if (run.i_mid == 0.0)
      mxi::print("Intensities: profile fitted\n");
    else if (std::isinf(run.i_mid))
      mxi::print("Intensities: summation\n");
    else
      mxi::print(
          "Intensities: profile fitted, crossing to summation at I = %.0f\n",
          run.i_mid);
    if (run.covariance.ok) {
      double big = 0.0, total = 0.0;
      for (std::size_t k = 0; k < run.g_variance.size(); ++k) {
        const double f = std::sqrt(run.g_variance[k]) / run.g[k];
        big = std::fmax(big, f);
        total += f;
      }
      mxi::print("Scale uncertainties: sigma(g)/g %.4f on average, %.4f at "
                 "most; goodness of "
                 "fit %.3f on %zu degrees of freedom; carried into each "
                 "variance before the "
                 "error model\n",
                 total / static_cast<double>(run.g_variance.size()), big,
                 run.covariance.goodness_of_fit,
                 run.covariance.degrees_of_freedom);
    } else {
      mxi::print("Scale uncertainties: the normal matrix could not be "
                 "inverted; none carried\n");
    }
    if (run.error_model.split)
      mxi::print("Error model: a = %.4f for the variance with no signal, %.4f "
                 "for the rest, b = %.4f, from %zu observations\n",
                 run.error_model.a_bg, run.error_model.a, run.error_model.b,
                 run.error_model.used);
    else
      mxi::print("Error model: a = %.4f, b = %.4f, from %zu observations\n",
                 run.error_model.a, run.error_model.b, run.error_model.used);
    if (!run.error_model.split_refused.empty())
      mxi::print("  not split by background and signal, though integration "
                 "wrote the variance with no signal: %s\n",
                 run.error_model.split_refused.c_str());
    mxi::print("%zu outliers\n", run.outliers);

    MergingShell all;
    const std::int32_t shells =
        static_cast<std::int32_t>(args.number("--shells", 20.0));
    const std::vector<MergingShell> table = merging_statistics(
        data, run.g, group, *experiments[0].crystal, shells, &all);
    phase("merging statistics");
    print_merging_table(table, all);

    // The resolution limit, as dials.estimate_resolution finds it: a tanh in
    // d*^2 through CC half in 50 bins of equal count, where it crosses 0.3;
    // and where CC half stops being significant at the 0.1 level.
    std::size_t wilson = 0;
    const std::vector<ResolutionBin> bins = cc_half_bins(
        data, run.g, *experiments[0].crystal, 50, 10, 0.1, &wilson);
    const ResolutionEstimate res = estimate_resolution(bins, cc_half_limit);
    phase("the resolution limit");
    mxi::print("\nRemoving %zu Wilson outliers with E^2 >= 16.0\n", wilson);
    if (res.d_min_cc_half > 0.0)
      mxi::print("Resolution cc_half:       %.2f\n", res.d_min_cc_half);
    else
      mxi::print("Resolution cc_half:       none found\n");
    if (res.d_min_significance > 0.0)
      mxi::print("Resolution cc_half_significance_level:    %.2f\n",
                 res.d_min_significance);
    else
      mxi::print("Resolution cc_half_significance_level:    none found\n");

    // "Suggested": the same summary, cut at the CC half limit -- unless a
    // limit was given with --d-min, which is the cut already chosen; a column
    // cut somewhere else beside it would be a second answer to a question
    // already settled. The estimate above is still printed.
    MergingShell suggested;
    const bool cut = res.d_min_cc_half > 0.0 && !args.has("--d-min") &&
                     !args.has("--d-min-auto");
    if (cut) {
      ScaleData to_limit = data;
      for (std::size_t i = 0; i < to_limit.size(); ++i) {
        const Miller &m = to_limit.unique[to_limit.group[i]];
        if (experiments[0].crystal->d_spacing(m[0], m[1], m[2]) <
            res.d_min_cc_half)
          to_limit.outlier[i] = true;
      }
      merging_statistics(to_limit, run.g, group, *experiments[0].crystal,
                         shells, &suggested);
    }
    phase("the suggested cut");

    // Above the summary (Graeme): how well the sigmas describe the scatter:
    // each observation against its
    // equivalents' mean without it, before the error model and after; 1 where
    // right, the robust column apart from the plain where a few observations
    // are wild (docs/scaling.md, "The calibration").
    const std::vector<CalibrationRow> by_d =
        calibration(run.data, run.g, true, 10);
    const std::vector<CalibrationRow> by_i =
        calibration(run.data, run.g, false, 6);
    const auto say = [](const char *title,
                        const std::vector<CalibrationRow> &rows,
                        bool resolution) {
      if (rows.empty())
        return;
      mxi::print("\nThe sigmas' calibration %s: (I - <I> of the others) / "
                 "sigma, its variance -- 1 where right\n",
                 title);
      mxi::print("  %9s %9s %8s %9s %9s %9s %9s\n",
                 resolution ? "d_max" : "<I> from", resolution ? "d_min" : "to",
                 "n", "raw", "robust", "final", "robust");
      for (const CalibrationRow &r : rows)
        mxi::print("  %9.2f %9.2f %8zu %9.3f %9.3f %9.3f %9.3f\n", r.lo, r.hi,
                   r.n, r.raw_ms, r.raw_robust, r.final_ms, r.final_robust);
    };
    say("by resolution", by_d, true);
    say("by intensity", by_i, false);

    // The summary dials.scale ends with: overall, the lowest shell and the
    // highest, and the data cut at the suggested limit (print_merging_summary,
    // shared with mxi merge).
    print_merging_summary(table, all, cut ? &suggested : nullptr,
                          group.centrosymmetric());

    // dials.scale's columns and flags, so that dials.merge and dials.export
    // take the table on.
    write_scaling(reflections, data, run.g, run.g_variance);
    // The cell from two-theta, from the view before it is moved into the
    // table written.
    const TwoThetaResult two_theta =
        two_theta_refine(experiments, reflections, group);
    const rflx::Outputs out = rflx::outputs(args, "scaled");
    const ExperimentList written = whole_again(whole, views, experiments);
    Table written_table =
        rows_again(std::move(reflections), crystal_less, views, written);
    json::Value document = experiments_to_json(written);
    // The scale model, as dials.scale writes its scaling_model (outstanding
    // item 26): one entry a lattice, the experiment pointing at it. mxi's own
    // type, mxi_physical -- the same three corrections as DIALS's physical
    // model, but cubic B-splines where DIALS smooths with Gaussians, so its
    // numbers in DIALS's type would be read wrongly; everything needed to
    // evaluate g for an observation without mxi (docs/scaling.md).
    // Only into a .rflx: a .expt is DIALS's, which cannot read mxi_physical
    // (mxi_convert leaves it out too).
    if (!out.rflx.empty()) {
      const std::size_t np = run.model.size();
      const bool have_esd =
          run.covariance.ok && run.covariance.matrix.size() == np * np;
      const auto block = [&](std::size_t from, std::size_t count) {
        json::Array values, esds;
        for (std::size_t k = 0; k < count; ++k) {
          values.push_back(json::Value(run.model.parameters[from + k]));
          esds.push_back(json::Value(
              have_esd
                  ? std::sqrt(std::fmax(
                        run.covariance.matrix[(from + k) * np + from + k], 0.0))
                  : 0.0));
        }
        json::Object out;
        out["n_parameters"] = json::Value(static_cast<std::int64_t>(count));
        out["parameters"] = json::Value(std::move(values));
        out["est_standard_devs"] = json::Value(std::move(esds));
        return json::Value(std::move(out));
      };
      json::Object error;
      error["a"] = json::Value(run.error_model.a);
      error["b"] = json::Value(run.error_model.b);
      error["a_background"] = json::Value(
          run.error_model.split ? run.error_model.a_bg : run.error_model.a);
      error["split"] = json::Value(run.error_model.split ? std::int64_t{1}
                                                         : std::int64_t{0});
      error["formula"] = json::Value(std::string(
          "sigma'^2 = a_background^2 V_background + a^2 (V_signal + V_scale) "
          "+ a^2 b^2 I^2; one a for both when not split"));
      json::Array models;
      json::Array &exps = document.as_object()["experiment"].as_array();
      for (std::size_t w = 0; w < run.model.sweeps() && w < experiments.size();
           ++w) {
        const ScaleModelShape &shape = run.model.shape(w);
        json::Object m;
        m["__id__"] = json::Value(std::string("mxi_physical"));
        m["is_scaled"] = json::Value(true);
        m["scale"] = block(run.model.first_scale(w), shape.scale_points);
        m["decay"] = block(run.model.first_decay(w), shape.decay_points);
        json::Value abs =
            block(run.model.first_absorption(w), harmonic_count(shape.lmax));
        abs.as_object()["lmax"] =
            json::Value(static_cast<std::int64_t>(shape.lmax));
        m["absorption"] = std::move(abs);
        m["error_model"] = json::Value(error);
        json::Object how;
        how["g"] = json::Value(std::string(
            "g = C(t) exp(B(t) / 2d^2) (1 + sum_k a_k Y_k); the intensity "
            "scaled is I lp / qe / g, profile fitted, or I lp / (qe "
            "partiality) / g, summed; a split reflection's pieces made one "
            "first"));
        how["t"] =
            json::Value(std::string("the observation's place in its scan, (z - "
                                    "(first image - 1)) / images, "
                                    "z from xyzcal.px; C and B both at t"));
        how["spline"] = json::Value(std::string(
            "uniform cubic B-spline of n points on [0, 1], n + 1 segments: "
            "segment i = floor(t (n + 1)), f = t (n + 1) - i, draws on "
            "P[clamp(i + k - 2, 0, n - 1)], k = 0..3, with weights "
            "(1 - 3f + 3f^2 - f^3)/6, (4 - 6f^2 + 3f^3)/6, "
            "(1 + 3f + 3f^2 - 3f^3)/6, f^3/6; one point: constant"));
        how["harmonics"] = json::Value(std::string(
            "real spherical harmonics, l = 1..lmax, m = -l..l, orthonormal, "
            "no Condon-Shortley sign; Y_k the mean of their values at s1 "
            "and at -s0, each in the crystal frame"));
        m["configuration"] = json::Value(std::move(how));
        const std::size_t at =
            w < views.position.size() ? views.position[w] : w;
        if (at < exps.size())
          exps[at].as_object()["scaling_model"] =
              json::Value(static_cast<std::int64_t>(models.size()));
        models.push_back(json::Value(std::move(m)));
      }
      document.as_object()["scaling_model"] = json::Value(std::move(models));
    }
    // The summary: the model, the error model, the merging statistics and
    // the resolution -- what a crystallographer judges the data by.
    Summary summary("mxi_scale", args.positional[0]);
    for (const auto &[name, rows] :
         {std::pair<const char *, const std::vector<CalibrationRow> *>{
              "calibration_by_resolution", &by_d},
          {"calibration_by_intensity", &by_i}}) {
      if (rows->empty())
        continue;
      std::vector<json::Value> c_lo, c_hi, c_n, c_rm, c_rr, c_fm, c_fr;
      for (const CalibrationRow &r : *rows) {
        c_lo.push_back(json::Value(r.lo));
        c_hi.push_back(json::Value(r.hi));
        c_n.push_back(json::Value(static_cast<std::int64_t>(r.n)));
        c_rm.push_back(json::Value(r.raw_ms));
        c_rr.push_back(json::Value(r.raw_robust));
        c_fm.push_back(json::Value(r.final_ms));
        c_fr.push_back(json::Value(r.final_robust));
      }
      summary.table(
          name,
          {"from", "to", "n", "raw", "raw_robust", "final", "final_robust"},
          {c_lo, c_hi, c_n, c_rm, c_rr, c_fm, c_fr});
    }
    // The cell from two-theta, as dials.two_theta_refine refines it: the
    // cell alone against every scaled reflection's observed scattering angle,
    // constrained to the space group's crystal system -- the cell's e.s.d.s,
    // where refinement's covariance had given them (docs/scaling.md).
    {
      const TwoThetaResult &tt = two_theta;
      if (tt.valid) {
        const UnitCell &c = tt.cell;
        // Laid out to be copied (Graeme, 24 November): the cell on a line of
        // its own, and the space group as CCP4 writes it, without spaces.
        std::string symbol = group.name();
        symbol.erase(std::remove(symbol.begin(), symbol.end(), ' '),
                     symbol.end());
        mxi::print("\nAfter refinement from two-theta (%zu reflections, %s, "
                   "RMSD %.4f deg)\n\n",
                   tt.reflections, name_of(tt.system), tt.rmsd_deg);
        mxi::print(
            "Unit cell: %s %s %s %s %s %s\n", with_esd(c.a, tt.esd[0]).c_str(),
            with_esd(c.b, tt.esd[1]).c_str(), with_esd(c.c, tt.esd[2]).c_str(),
            with_esd(c.alpha, tt.esd[3], 3).c_str(),
            with_esd(c.beta, tt.esd[4], 3).c_str(),
            with_esd(c.gamma, tt.esd[5], 3).c_str());
        mxi::print("Symmetry: %s\n", symbol.c_str());
        json::Array cell, esd;
        const double v[6] = {c.a, c.b, c.c, c.alpha, c.beta, c.gamma};
        for (std::size_t k = 0; k < 6; ++k) {
          cell.push_back(json::Value(v[k]));
          esd.push_back(json::Value(tt.esd[k]));
        }
        summary.set("two_theta_cell", json::Value(std::move(cell)));
        summary.set("two_theta_cell_esd", json::Value(std::move(esd)));
        summary.set("two_theta_reflections",
                    json::Value(static_cast<std::int64_t>(tt.reflections)));
        summary.set("two_theta_rmsd_deg", json::Value(tt.rmsd_deg));
        summary.set("two_theta_system",
                    json::Value(std::string(name_of(tt.system))));
      } else {
        mxi::print("Cell from two-theta: not refined, %s\n", tt.why.c_str());
      }
    }
    {
      const UnitCell cell = experiments[0].crystal->cell();
      summary.set("cell",
                  json::Value(json::Array{
                      json::Value(cell.a), json::Value(cell.b),
                      json::Value(cell.c), json::Value(cell.alpha),
                      json::Value(cell.beta), json::Value(cell.gamma)}));
      summary.set("error_model_a", json::Value(run.error_model.a));
      summary.set("error_model_b", json::Value(run.error_model.b));
      if (run.error_model.split)
        summary.set("error_model_a_background",
                    json::Value(run.error_model.a_bg));
      summary.set("outliers",
                  json::Value(static_cast<std::int64_t>(run.outliers)));
      summary.set("observations",
                  json::Value(static_cast<std::int64_t>(all.observations)));
      summary.set("unique", json::Value(static_cast<std::int64_t>(all.unique)));
      if (res.d_min_cc_half > 0.0)
        summary.set("resolution_cc_half", json::Value(res.d_min_cc_half));
      if (res.d_min_significance > 0.0)
        summary.set("resolution_cc_half_significance",
                    json::Value(res.d_min_significance));

      // A centrosymmetric group's summary has no anomalous columns, which the
      // report, mxi-ui and mxeq's regression all take as absent.
      const bool anomalous_columns = !group.centrosymmetric();
      const auto shells_table =
          [&](const std::vector<const MergingShell *> &rows,
              const std::vector<std::string> &labels) {
            std::vector<std::vector<json::Value>> c(anomalous_columns ? 18
                                                                      : 13);
            for (std::size_t k = 0; k < rows.size(); ++k) {
              const MergingShell &m = *rows[k];
              c[0].push_back(json::Value(labels.empty() ? std::to_string(k + 1)
                                                        : labels[k]));
              c[1].push_back(json::Value(m.d_max));
              c[2].push_back(json::Value(m.d_min));
              c[3].push_back(
                  json::Value(static_cast<std::int64_t>(m.observations)));
              c[4].push_back(json::Value(static_cast<std::int64_t>(m.unique)));
              c[5].push_back(json::Value(m.multiplicity));
              c[6].push_back(json::Value(100.0 * m.completeness));
              c[7].push_back(json::Value(m.mean_i));
              c[8].push_back(json::Value(m.i_over_sigma));
              c[9].push_back(json::Value(m.rmerge));
              c[10].push_back(json::Value(m.rmeas));
              c[11].push_back(json::Value(m.rpim));
              c[12].push_back(json::Value(m.cc_half));
              if (!anomalous_columns)
                continue;
              c[13].push_back(json::Value(100.0 * m.anom_completeness));
              c[14].push_back(json::Value(m.anom_multiplicity));
              c[15].push_back(json::Value(m.cc_anom));
              c[16].push_back(json::Value(m.anom_slope));
              c[17].push_back(json::Value(m.anom_slope_random));
            }
            return c;
          };
      std::vector<std::string> names = {"shell",
                                        "d_max",
                                        "d_min",
                                        "observations",
                                        "unique",
                                        "multiplicity",
                                        "completeness",
                                        "mean_i",
                                        "i_over_sigma",
                                        "rmerge",
                                        "rmeas",
                                        "rpim",
                                        "cc_half",
                                        "anom_completeness",
                                        "anom_multiplicity",
                                        "cc_anom",
                                        "anom_slope",
                                        "anom_slope_random"};
      if (!anomalous_columns)
        names.resize(13);
      summary.set("centrosymmetric", json::Value(!anomalous_columns));
      std::vector<const MergingShell *> rows;
      for (const MergingShell &m : table)
        rows.push_back(&m);
      summary.table("merging_by_resolution", names, shells_table(rows, {}));
      std::vector<const MergingShell *> top = {&all, &table.front(),
                                               &table.back()};
      std::vector<std::string> labels = {"overall", "low", "high"};
      if (cut) {
        top.push_back(&suggested);
        labels.push_back("suggested");
      }
      summary.table("merging_summary", names, shells_table(top, labels));
    }
    const json::Value summary_document = summary.document();
    rflx::write_outputs(out, &document, &written_table, "mxi_scale",
                        &summary_document);
    mxi::print("\nWrote %s\n", rflx::describe(out).c_str());
    phase("writing");
    timing.report(mxi::Stream::out);
  } catch (const std::exception &error) {
    mxi::eprint("mxi scale: %s\n", error.what());
    return 1;
  }
  return 0;
}

} // namespace mxi

// The program's entry, run by mxi (scale) -- apps/mxi.cc.
int mxi_scale_main(int argc, char **argv) {
  // Mirrored to mxi_scale.log in the working directory, as DIALS writes
  // dials.scale.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_scale.log");
  return mxi::run_scale(argc, argv);
}

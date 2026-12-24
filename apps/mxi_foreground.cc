// mxi foreground: predict reflections and mark their integration regions, so
// the profile model can be looked at against the images.
//
//   mxi foreground refined.rflx                   -> foreground.rflx
//   mxi-view foreground.rflx --pixels
//
// or for DIALS's viewer, the pair:
//
//   mxi foreground refined.rflx -o masked.refl    -> foreground.expt too
//   dials.image_viewer foreground.expt masked.refl
//
// Every lattice of the file, each with its own profile model.
//
// The shoeboxes carry no counts. Nothing here has read an image, and invented
// values would be worse than none: what this shows is WHERE the model says the
// signal is, drawn over the real image by the viewer.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "../src/expt.hh"
#include "../src/refl.hh"
#include "args.hh"
#include "log_mirror.hh"
#include "mask.hh"
#include "output.hh"
#include "predict.hh"
#include "processing.hh"
#include "profile_model.hh"
#include "rflx.hh"
#include "shoebox.hh"
#include "timing.hh"
#include "views.hh"

namespace mxi {

namespace {

void usage(const char *program) {
  mxi::print(
      "usage: %s [options] FILE.rflx | EXPT [REFL]\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "\n"
      "Predict each lattice's reflections and mark the n-sigma region of each\n"
      "in its mask, for mxi-view --pixels or dials.image_viewer. Pixel values\n"
      "are left at zero.\n"
      "\n"
      "  -o FILE           where to write (foreground.rflx); or, naming a\n"
      "                    .refl, the DIALS pair\n"
      "  --output-expt F --output-refl F   the DIALS pair, each half named\n"
      "  --n-sigma N       the foreground spans plus and minus N sigma (3)\n"
      "  --box-scale S     the box is S times wider than the foreground on "
      "the\n"
      "                    detector, to hold background (2)\n"
      "  --sigma-b B --sigma-m M   use these instead of estimating them\n"
      "  --d-min D         resolution limit for prediction\n"
      "  --shape dials|box|ellipsoid   dials is DIALS's rule, integration's\n"
      "                    default: a circle in eps1 and eps2 judged at each\n"
      "                    pixel's nearest corner, on every image of the box;\n"
      "                    the box is Kabsch's mask, each coordinate "
      "separately\n"
      "                    within n sigma; the ellipsoid is the surface the\n"
      "                    Gaussian is actually constant on, pi/6 of the box\n"
      "                    (dials)\n"
      "  --min-zeta Z      skip reflections whose zeta is below Z (0.05)\n"
      "  --first-image N --last-image N   restrict to part of the scan; a "
      "whole\n"
      "                    sweep of shoeboxes does not fit in memory\n"
      "  --timing          where the time goes\n",
      program);
}

// A reflection predicted and its region marked, with its lattice's place in
// the file's experiment list. Its shoebox is encoded and dropped.
struct Marked {
  Prediction prediction;
  std::array<std::int32_t, 6> bbox;
  std::size_t experiment;
};

struct Everything {
  std::vector<Marked> marked;
  std::string blob;
  std::size_t voxels = 0;
  std::size_t foreground = 0;
};

// The profile model from one lattice's spots, whichever of its two widths is
// not given already: the calculation mxi profile does and reports.
void estimate(const Experiment &e, std::size_t experiment, const Table &strong,
              const std::vector<Shoebox> &boxes, MaskOptions *options) {
  const Column &s = strong.at("s1");
  const Column &cal = strong.at("xyzcal.mm");
  const bool has_flags = strong.has("flags");
  const bool has_id = strong.has("id");
  std::vector<Shoebox> selected;
  std::vector<Vec3> beams;
  std::vector<RangeSample> samples;
  for (std::size_t i = 0; i < strong.nrows && i < boxes.size(); ++i) {
    if (has_id &&
        strong.at("id").integer(i) != static_cast<std::int64_t>(experiment)) {
      continue;
    }
    if (has_flags &&
        (strong.at("flags").integer(i) & flag::kUsedInRefinement) == 0) {
      continue;
    }
    const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
    const double zeta = compute_zeta(e, beam);
    if (std::fabs(zeta) < options->min_zeta)
      continue;
    if (!has_prediction(strong, i))
      continue;
    selected.push_back(boxes[i]);
    beams.push_back(beam);
    for (const RangeSample &sample :
         range_samples(e, boxes[i], cal.real(i, 2), zeta)) {
      samples.push_back(sample);
    }
  }
  std::size_t used = 0;
  if (!(options->sigma_d > 0.0))
    options->sigma_d = beam_divergence(e, selected, beams, &used);
  if (!(options->sigma_m > 0.0)) {
    options->sigma_m =
        reflecting_range(samples, Scan::radians(e.scan.osc_width), 0.0);
  }
  mxi::print("profile model from %zu spots\n", selected.size());
}

// One lattice's reflections predicted, and each one's region marked.
void mark_lattice(const Experiment &e, std::size_t experiment,
                  const MaskOptions &options, const Arguments &args,
                  Everything *all) {
  PredictOptions predict_options;
  predict_options.d_min = args.number("--d-min", 0.0);
  // Past the scan's ends as far as a box reaches back in, as mxi integrate
  // predicts: the partials there have foregrounds on its first and last
  // images. Those whose boxes do not reach are left out unremarked.
  predict_options.padding = prediction_padding(options, e.scan);
  const std::vector<Prediction> predictions = predict(e, predict_options);
  const auto padded = [&](const Prediction &p) {
    return p.z < e.scan.z_first() || p.z > e.scan.z_last();
  };
  const std::size_t in_scan = static_cast<std::size_t>(
      std::count_if(predictions.begin(), predictions.end(),
                    [&](const Prediction &p) { return !padded(p); }));
  mxi::print("%zu reflections predicted\n", in_scan);

  // An image range, because a whole sweep of shoeboxes may not fit in memory
  // and is not what anyone looks at.
  const double first_image = args.number("--first-image", e.scan.z_first());
  const double last_image = args.number("--last-image", e.scan.z_last());

  const std::size_t before_this = all->marked.size();
  std::size_t skipped_zeta = 0, skipped_box = 0, skipped_range = 0;
  for (const Prediction &p : predictions) {
    // One of the padding's is kept only past an end of the range that is
    // the scan's own end, and is counted only if it is kept.
    const bool outside = padded(p);
    const bool before =
        p.z < first_image && !(outside && first_image <= e.scan.z_first());
    const bool after =
        p.z > last_image && !(outside && last_image >= e.scan.z_last());
    if (before || after) {
      if (!outside)
        ++skipped_range;
      continue;
    }
    Shoebox box;
    if (!build_shoebox(e, p, options, &box)) {
      if (outside)
        continue;
      const KabschFrame frame = kabsch_frame(e, p.s1);
      if (!frame.valid || std::fabs(frame.zeta) < options.min_zeta) {
        ++skipped_zeta;
      } else {
        ++skipped_box;
      }
      continue;
    }
    // Encoded and discarded one at a time. Keeping the boxes and their
    // encoding at once doubles the peak for no reason.
    all->blob += encode_shoeboxes({box});
    all->voxels += box.size();
    for (std::uint8_t m : box.mask) {
      if (m & shoebox_mask::kForeground)
        ++all->foreground;
    }
    Marked one;
    one.prediction = p;
    one.experiment = experiment;
    for (std::size_t k = 0; k < 6; ++k)
      one.bbox[k] = box.bbox[k];
    all->marked.push_back(one);
  }
  mxi::print("%zu shoeboxes; %zu outside the image range, %zu skipped for "
             "zeta, %zu for leaving the scan\n",
             all->marked.size() - before_this, skipped_range, skipped_zeta,
             skipped_box);
}

// The reflection table, its ids the whole experiment list's.
Table table_of(Everything all, const ExperimentList &experiments,
               const json::Value &document) {
  const json::Array &entries = document["experiment"].as_array();
  Table out;
  const std::vector<Marked> &marked = all.marked;
  out.nrows = marked.size();
  Column &miller = out.int_column("miller_index", "cctbx::miller::index<>", 3);
  Column &panel = out.int_column("panel", "std::size_t", 1);
  Column &id = out.int_column("id", "int", 1);
  Column &imageset = out.int_column("imageset_id", "int", 1);
  Column &flags = out.int_column("flags", "std::size_t", 1);
  Column &entering = out.int_column("entering", "bool", 1);
  Column &bbox = out.int_column("bbox", "int6", 6);
  Column &cal_px = out.real_column("xyzcal.px", "vec3<double>", 3);
  Column &cal_mm = out.real_column("xyzcal.mm", "vec3<double>", 3);
  Column &s1 = out.real_column("s1", "vec3<double>", 3);

  for (std::size_t i = 0; i < marked.size(); ++i) {
    const Prediction &p = marked[i].prediction;
    const Experiment &e = experiments[marked[i].experiment];
    const json::Value &set = entries.at(marked[i].experiment)["imageset"];
    miller.ints[i * 3 + 0] = p.h;
    miller.ints[i * 3 + 1] = p.k;
    miller.ints[i * 3 + 2] = p.l;
    panel.ints[i] = static_cast<std::int64_t>(p.panel);
    id.ints[i] = static_cast<std::int64_t>(marked[i].experiment);
    imageset.ints[i] =
        set.is_number() ? static_cast<std::int64_t>(set.as_number()) : 0;
    // Predicted, not observed: nothing here has seen an image.
    flags.ints[i] = flag::kPredicted | flag::kIndexed;
    entering.ints[i] =
        p.s1.dot(e.goniometer.lab_axis().cross(e.beam.s0())) > 0.0 ? 1 : 0;
    for (std::size_t k = 0; k < 6; ++k)
      bbox.ints[i * 6 + k] = marked[i].bbox[k];
    cal_px.reals[i * 3 + 0] = p.px_fast;
    cal_px.reals[i * 3 + 1] = p.px_slow;
    cal_px.reals[i * 3 + 2] = p.z;
    const auto mm = e.detector[p.panel].px_to_mm(p.px_fast, p.px_slow);
    cal_mm.reals[i * 3 + 0] = mm.first;
    cal_mm.reals[i * 3 + 1] = mm.second;
    cal_mm.reals[i * 3 + 2] = p.phi;
    for (std::int32_t k = 0; k < 3; ++k)
      s1.reals[i * 3 + static_cast<std::size_t>(k)] = p.s1[k];
  }

  Table::Opaque column;
  column.type = "Shoebox<>";
  column.bytes = std::move(all.blob);
  column.rows = marked.size();
  out.set_opaque("shoebox", std::move(column));
  // The identifiers tie the table to the experiments; without them dials
  // refuses the pair rather than drawing anything.
  for (std::size_t i = 0; i < experiments.size(); ++i) {
    if (!experiments[i].identifier.empty())
      out.identifiers[i] = experiments[i].identifier;
  }
  return out;
}

} // namespace

int run_foreground(int argc, char **argv) {
  const std::set<std::string> known = {
      "--timing",      "-o",           "--n-sigma",  "--sigma-b",
      "--sigma-m",     "--d-min",      "--min-zeta", "--box-scale",
      "--first-image", "--last-image", "--shape",    "--output-expt",
      "--output-refl"};
  std::set<std::string> takes_value = known;
  takes_value.erase("--timing");
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  Timing timing(args.has("--timing"));
  double mark = Timing::now();
  if (args.help) {
    usage(argv[0]);
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi foreground: %s\n", args.error.c_str());
    return 2;
  }
  if (args.positional.empty() || args.positional.size() > 2) {
    mxi::eprint(
        "mxi foreground: expected a .rflx, or an .expt and optionally a "
        ".refl\n");
    usage(argv[0]);
    return 2;
  }

  try {
    const std::string &in = args.positional[0];
    const json::Value document = read_experiment_document(in);
    const ExperimentList experiments = experiments_from_json(document);
    timing.add("reading", Timing::now() - mark);
    mark = Timing::now();
    // The lattices: mxi's own files keep each sweep's crystal-less experiment
    // first, which predicts nothing.
    const std::vector<std::size_t> lattices = lattices_of(experiments).position;
    if (lattices.empty()) {
      mxi::eprint(
          "mxi foreground: %s has no crystal to predict from: mxi index "
          "finds one\n",
          in.c_str());
      return 1;
    }

    MaskOptions options;
    options.n_sigma = args.number("--n-sigma", 3.0);
    options.box_scale = args.number("--box-scale", 2.0);
    options.min_zeta = args.number("--min-zeta", 0.05);
    const std::string shape = args.value("--shape", "dials");
    if (shape == "ellipsoid") {
      options.shape = RegionShape::kEllipsoid;
    } else if (shape == "box") {
      options.shape = RegionShape::kBox;
    } else if (shape == "dials") {
      options.shape = RegionShape::kDials;
    } else {
      mxi::eprint("mxi foreground: --shape is dials, box or ellipsoid\n");
      return 2;
    }
    options.sigma_d = args.number("--sigma-b", 0.0);
    options.sigma_m = args.number("--sigma-m", 0.0);

    // Estimated from each lattice's strong spots unless given.
    Table strong;
    std::vector<Shoebox> boxes;
    if (!(options.sigma_d > 0.0) || !(options.sigma_m > 0.0)) {
      if (args.positional.size() < 2) {
        mxi::eprint(
            "mxi foreground: give a .rflx, or a .refl beside the .expt, to "
            "estimate the profile model from, or --sigma-b and --sigma-m\n");
        return 2;
      }
      strong = read_reflections(args.positional[1]);
      boxes = decode_shoeboxes(strong);
      if (boxes.empty()) {
        mxi::eprint("mxi foreground: %s has no shoeboxes, so the profile model "
                    "cannot be estimated from it: give the refined file, or "
                    "--sigma-b and --sigma-m\n",
                    args.positional[1].c_str());
        return 1;
      }
    }

    Everything all;
    for (std::size_t experiment : lattices) {
      const Experiment &e = experiments[experiment];
      if (lattices.size() > 1)
        mxi::print("\nExperiment %zu\n", experiment);
      MaskOptions own = options;
      if (!(own.sigma_d > 0.0) || !(own.sigma_m > 0.0))
        estimate(e, experiment, strong, boxes, &own);
      mxi::print("sigma_b %.6f  sigma_m %.6f  n_sigma %.1f  shape %s\n",
                 own.sigma_d, own.sigma_m, own.n_sigma, shape.c_str());
      if (!(own.sigma_d > 0.0) || !(own.sigma_m > 0.0)) {
        mxi::eprint("mxi foreground: the profile model came out empty\n");
        return 1;
      }
      mark_lattice(e, experiment, own, args, &all);
    }
    if (all.marked.empty()) {
      mxi::eprint("mxi foreground: nothing to write\n");
      return 1;
    }

    // How much of the box the region fills, and how much of the model's
    // density it holds, so the two shapes can be compared on the numbers as
    // well as by eye.
    if (lattices.size() > 1)
      mxi::print("\n");
    mxi::print("%zu of %zu voxels marked (%.1f%%)\n", all.foreground,
               all.voxels,
               100.0 * static_cast<double>(all.foreground) /
                   static_cast<double>(all.voxels));
    mxi::print(
        "a three-dimensional Gaussian holds %.4f inside the box and %.4f\n"
        "inside the ellipsoid at n = 3\n",
        0.99187, 0.97071);

    // Not masked.rflx: that is where mxi-view saves a mask drawn by hand.
    const rflx::Outputs out = rflx::outputs(args, "foreground");
    Summary step("mxi_foreground", in);
    step.set("lattices",
             json::Value(static_cast<std::int64_t>(lattices.size())));
    step.set("reflections",
             json::Value(static_cast<std::int64_t>(all.marked.size())));
    const json::Value steps = step.document();
    Table table = table_of(std::move(all), experiments, document);
    if (!out.rflx.empty())
      rflx::write(out.rflx, &document, &table, "mxi_foreground", false, &steps);
    if (!out.refl.empty()) {
      // DIALS's pair, without the crystal-less experiments, as mxi convert
      // writes it.
      rflx::Outputs pair = out;
      pair.rflx.clear();
      const json::Value dials = dials_form(document, &table);
      rflx::write_outputs(pair, &dials, &table, "mxi_foreground");
    }
    mxi::print("Wrote %s\n", rflx::describe(out).c_str());
    if (!out.rflx.empty())
      mxi::print("\n  mxi-view %s --pixels\n", out.rflx.c_str());
    if (!out.refl.empty())
      mxi::print("\n  dials.image_viewer %s %s\n", out.expt.c_str(),
                 out.refl.c_str());
    timing.add("computing, printing and writing", Timing::now() - mark);
    timing.report(mxi::Stream::out);
    return 0;
  } catch (const std::exception &e) {
    mxi::eprint("mxi foreground: %s\n", e.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (foreground) -- apps/mxi.cc.
int mxi_foreground_main(int argc, char **argv) {
  // Mirrored to mxi_foreground.log in the working directory, as DIALS writes
  // dials.<program>.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_foreground.log");
  return mxi::run_foreground(argc, argv);
}

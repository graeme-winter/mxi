// mxi integrate: summation integration on real images.
//
//   mxi integrate refined.rflx --d-min 2.0        -> integrated.rflx
//   mxi integrate refined.rflx --save-shoeboxes   # keep the pixels and mask
//
// Predicts, builds each reflection's measurement box, fills it from the
// images, fits the background and sums the foreground. The table's columns are
// DIALS's: with -o NAME.refl, or by `mxi convert`, `dials.show`,
// `dials.image_viewer` and dials.scale read it, and `intensity.sum.value` can
// be compared with DIALS' own directly.
//
// --save-shoeboxes keeps the pixels and the mask in the table, as
// mxi foreground does. They are large -- a megabyte per hundred reflections --
// and they are the difference between "the intensity is wrong" and "the
// intensity is wrong because the mask is here and the spot is there".

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <exception>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "../src/expt.hh"
#include "../src/parallel.hh"
#include "../src/progress.hh"
#include "../src/refl.hh"
#include "../src/untrusted.hh"
#include "args.hh"
#include "background.hh"
#include "box_pool.hh"
#include "fill_row.hh"
#include "fit_batch.hh"
#include "integrate.hh"
#include "log_mirror.hh"
#include "mask.hh"
#include "postrefine.hh"
#include "predict.hh"
#include "processing.hh"
#include "profile_model.hh"
#include "reference.hh"
#include "shoebox.hh"
#include "summary.hh"
#include "timing.hh"
#include "views.hh"

#include "decompress.hh"
#include "image_series.hh"
#include "output.hh"
#include "parallel.hh"
#include "rflx.hh"

#include <memory>
#include <stdexcept>

namespace mxi {

namespace {

// Integration's summaries, by resolution and overall, as the processing's
// summary keeps them (docs/output.md).
// How many reflections were profile fitted together with their neighbours
// (--fit-overlaps), where the table says.
void add_overlap_count(Summary &step, const Table &t) {
  if (!t.has("profile.fitted_together"))
    return;
  const Column &c = t.at("profile.fitted_together");
  std::int64_t n = 0;
  for (std::size_t r = 0; r < t.nrows; ++r)
    n += c.integer(r) != 0 ? 1 : 0;
  step.set("fitted_together", json::Value(n));
}

void add_integration_tables(Summary &step, const IntegrationSummary &in) {
  const auto columns = [](const std::vector<const SummaryRow *> &rows) {
    std::vector<std::vector<json::Value>> c(13);
    for (const SummaryRow *r : rows) {
      c[0].push_back(json::Value(r->d_max));
      c[1].push_back(json::Value(r->d_min));
      c[2].push_back(json::Value(static_cast<std::int64_t>(r->full)));
      c[3].push_back(json::Value(static_cast<std::int64_t>(r->partial)));
      c[4].push_back(json::Value(static_cast<std::int64_t>(r->summed)));
      c[5].push_back(json::Value(static_cast<std::int64_t>(r->fitted)));
      c[6].push_back(json::Value(r->background));
      c[7].push_back(json::Value(r->isigma_sum));
      c[8].push_back(json::Value(r->isigma_prf));
      c[9].push_back(json::Value(r->cc_prf));
      c[10].push_back(json::Value(r->rmsd_xy));
      c[11].push_back(json::Value(static_cast<std::int64_t>(r->n)));
      c[12].push_back(json::Value(static_cast<std::int64_t>(r->overloaded)));
    }
    return c;
  };
  const std::vector<std::string> names = {
      "d_max",      "d_min",       "full",       "partial",    "summed",
      "fitted",     "ibg",         "isigma_sum", "isigma_prf", "cc_prf",
      "rmsd_xy_px", "reflections", "overloaded"};
  std::vector<const SummaryRow *> shells;
  for (const SummaryRow &r : in.shells)
    shells.push_back(&r);
  step.table("by_resolution", names, columns(shells));
  step.table("overall", names, columns({&in.overall}));
  step.set("pearson_sum_prf", json::Value(in.pearson_sum_prf));
}

// The same summaries from an integrated table's own columns: for the runs of
// several sweeps joined, summarised as one.
std::optional<IntegrationSummary> summarise_table(const Table &t) {
  for (const char *c :
       {"d", "flags", "intensity.sum.value", "intensity.sum.variance",
        "intensity.prf.value", "intensity.prf.variance", "profile.correlation",
        "background.mean", "partiality", "xyzobs.px.value", "xyzcal.px",
        "xyzres.px.value"})
    if (!t.has(c))
      return std::nullopt;
  SummaryInput in;
  const std::size_t n = t.nrows;
  const auto reals = [&](const char *c) {
    const Column &col = t.at(c);
    return std::vector<double>(col.reals.begin(), col.reals.begin() + n);
  };
  in.d = reals("d");
  in.flags.assign(t.at("flags").ints.begin(), t.at("flags").ints.begin() + n);
  in.intensity_sum = reals("intensity.sum.value");
  in.variance_sum = reals("intensity.sum.variance");
  in.intensity_prf = reals("intensity.prf.value");
  in.variance_prf = reals("intensity.prf.variance");
  in.profile_correlation = reals("profile.correlation");
  in.background = reals("background.mean");
  in.partiality = reals("partiality");
  const Column &obs = t.at("xyzobs.px.value"), &cal = t.at("xyzcal.px"),
               &res = t.at("xyzres.px.value");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  in.res_fast.resize(n);
  in.res_slow.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const bool detected = std::isfinite(res.reals[i * 3 + 0]) &&
                          (in.flags[i] & flag::kIntegratedSum) != 0;
    in.res_fast[i] =
        detected ? obs.reals[i * 3 + 0] - cal.reals[i * 3 + 0] : nan;
    in.res_slow[i] =
        detected ? obs.reals[i * 3 + 1] - cal.reals[i * 3 + 1] : nan;
  }
  return summarise(in, 10);
}

// A joined run's processing summary: the input's steps, then integration's
// over every sweep's reflections together, its tables printed as well.
json::Value joined_summary(const std::string &input, const Table &joined,
                           const std::vector<Table> &runs_tables) {
  const std::size_t runs = runs_tables.size();
  Summary step("mxi_integrate", input);
  step.set("runs", json::Value(static_cast<std::int64_t>(runs)));
  // Each sweep's own summaries, as its run printed them, beside all
  // together's (Graeme: four runs, one graph).
  {
    json::Array each;
    for (std::size_t k = 0; k < runs; ++k) {
      if (const auto s = summarise_table(runs_tables[k])) {
        Summary one("", "");
        add_integration_tables(one, *s);
        json::Value doc = one.document();
        json::Object own = Summary::steps(doc).back().as_object();
        own.erase("program");
        own.erase("time");
        own["sweep"] = json::Value(static_cast<std::int64_t>(k));
        each.push_back(json::Value(std::move(own)));
      }
    }
    step.set("each_sweep", json::Value(std::move(each)));
  }
  step.set("reflections", json::Value(static_cast<std::int64_t>(joined.nrows)));
  if (const auto s = summarise_table(joined)) {
    mxi::print("\n=== All %zu together ===\n", runs);
    print_summary(mxi::Stream::out, *s);
    add_integration_tables(step, *s);
  }
  add_overlap_count(step, joined);
  return step.document();
}

//: Wall clock, in seconds. Wall rather than CPU: the question is how long
//: someone waits, and on a seven minute job most of the answer may be the
//: disk.
double now_wall() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

//: Frames decompressed ahead of the loop that consumes them.
//:
//: Decompressing is half of a large integration -- 158 of 310 seconds on ten
//: rotations -- and it is per frame with nothing shared, so it threads. What
//: does NOT thread is the bookkeeping: a shoebox spans several frames and is
//: opened, filled and closed in frame order, so the consumer must see frames
//: in order and one at a time.
//:
//: So the threads only fetch and decompress. They put finished frames into a
//: buffer keyed by frame number and the consumer takes them in sequence,
//: which keeps every shoebox decision on one thread and needs no locking
//: around the boxes at all. HDF5 cannot be entered from two threads at once,
//: so each worker holds its own Reader and the library's own mutex serialises
//: the fetch; the decompression, which is the expensive part, runs outside it.
//:
//: The buffer is bounded because a decompressed frame of a 16M detector is 72
//: MB and running ahead without limit would be a way to exhaust memory
//: instead of time.
class FrameQueue {
public:
  struct Decoded {
    std::int64_t number = -1;
    std::uint32_t bit_depth = 0;
    std::size_t height = 0;
    std::size_t width = 0;
    std::vector<std::uint8_t> pixels;
  };

  FrameQueue(std::size_t depth) : depth_(std::max<std::size_t>(depth, 1)) {}

  //: Called by a worker when a frame is ready. Never blocks.
  //:
  //: Bounding the buffer here deadlocks: a worker holding frame zero waits for
  //: room while the buffer is full of frames one to eight, and the consumer
  //: waits for frame zero. The bound belongs on how far ahead work is handed
  //: out, not on how much has come back -- see `wait_for_room`, which cannot
  //: deadlock because keys are handed out in order and the frame the consumer
  //: is waiting for was therefore claimed before any frame ahead of it.
  void put(Decoded frame) {
    std::lock_guard<std::mutex> held(lock_);
    ready_.emplace(frame.number, std::move(frame));
    arrived_.notify_all();
  }

  //: Called by a worker before it starts on `which`: holds it back until the
  //: consumer is close enough behind.
  void wait_for_room(std::size_t which) {
    std::unique_lock<std::mutex> held(lock_);
    room_.wait(held, [&] { return which < consumed_ + depth_ || stop_; });
  }

  //: Called by the consumer when it has finished with a frame.
  void consumed(std::size_t which) {
    std::lock_guard<std::mutex> held(lock_);
    consumed_ = which + 1;
    room_.notify_all();
  }

  //: Called by a worker that read nothing for a key, so the consumer does not
  //: wait for a frame that will never come.
  void skip(std::int64_t number) {
    std::unique_lock<std::mutex> held(lock_);
    missing_.insert(number);
    arrived_.notify_all();
  }

  //: The frame with this number, once some worker has produced it. False when
  //: no worker ever will.
  bool take(std::int64_t number, Decoded *out) {
    std::unique_lock<std::mutex> held(lock_);
    arrived_.wait(held, [&] {
      return ready_.count(number) > 0 || missing_.count(number) > 0 || stop_;
    });
    if (stop_)
      return false;
    const auto found = ready_.find(number);
    if (found == ready_.end()) {
      missing_.erase(number);
      return false;
    }
    *out = std::move(found->second);
    ready_.erase(found);
    room_.notify_all();
    return true;
  }

  void halt() {
    std::lock_guard<std::mutex> held(lock_);
    stop_ = true;
    arrived_.notify_all();
    room_.notify_all();
  }

private:
  std::mutex lock_;
  std::condition_variable arrived_;
  std::condition_variable room_;
  std::map<std::int64_t, Decoded> ready_;
  std::set<std::int64_t> missing_;
  std::size_t depth_;
  std::size_t consumed_ = 0;
  bool stop_ = false;
};

void usage(const char *program) {
  mxi::print(
      "usage: %s [options] REFINED.rflx | EXPT [INDEXED_REFL]\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "\n"
      "  -o FILE           where to write: one .rflx (integrated.rflx) of the\n"
      "                    reflections, the models and the profile model "
      "used;\n"
      "                    or, naming a .refl, the DIALS pair\n"
      "  --output-expt PATH   the DIALS pair's experiment list "
      "(integrated.expt)\n"
      "  --images PATH     the image file; by default the .expt's own\n"
      "                    imageset template is used\n"
      "  --postrefine      integrate, refine against the centres integration\n"
      "                    measured, and integrate again with the refined\n"
      "                    models, which are what --output-expt then holds.\n"
      "                    Removes the z offset the spot finder's centres\n"
      "                    leave in a refined model\n"
      "  --postrefine-points N   control points for its scan-varying pass;\n"
      "                    default one per 10 degrees, at least 5, as\n"
      "                    mxi refine --scan-varying\n"
      "  --sigma-b B --sigma-m M   profile model. Estimated from INDEXED_REFL\n"
      "                    if given -- indexed or refined reflections, not a\n"
      "                    spot finder's -- else taken from EXPT's profile "
      "block\n"
      "  --sigma-m-estimator extended|basic  sigma_m with each image weighted\n"
      "                    by its foreground counts (extended, the default, "
      "as\n"
      "                    DIALS's) or counted once (basic, mxi's before "
      "1.3.3,\n"
      "                    typically half as large again)\n"
      "  --n-sigma N       foreground spans plus and minus N sigma (3)\n"
      "  --foreground dials|box|ellipsoid  which pixels are foreground: "
      "DIALS's\n"
      "                    rule, a circle in eps1 and eps2 judged at each "
      "pixel's\n"
      "                    nearest corner, on every image of the box (dials, "
      "the\n"
      "                    default); each eps within n sigma at the centre "
      "(box,\n"
      "                    mxi's before 1.3.3); or the ellipsoid\n"
      "  --box-scale S     box is S times wider than the foreground (2, as "
      "DIALS)\n"
      "  --min-zeta Z      skip reflections nearer the rotation axis than "
      "this\n"
      "                    (0.05, as DIALS): no box, no reading, no part in "
      "the\n"
      "                    profile model. A reflection's extent in phi goes "
      "as\n"
      "                    1/|zeta|, so the smallest are forty images deep. "
      "0.2 to\n"
      "                    0.3 for several sweeps of a small molecule: a "
      "fifth of\n"
      "                    the outliers against Fc^2, no unique reflection "
      "lost\n"
      "  --d-min D         resolution limit\n"
      "  --d-max D         low resolution limit: nothing integrated with d "
      "above\n"
      "                    D A -- reflections beside a backstop, say\n"
      "  --first-image N --last-image N   restrict to part of the scan\n"
      "  --gain G          detector gain, counts per photon (1)\n"

      "  --save-background-parameters\n"
      "                    also write each reflection's background "
      "dispersion,\n"
      "                    variance over mean, over every background pixel "
      "and\n"
      "                    trimmed, with how many pixels: under investigation\n"
      "  --save-shoeboxes  keep the pixels and the mask in the output\n"
      "  --window N        frames read per chunk (64); boxes stay open across\n"
      "                    chunks, so this bounds memory, not re-reading\n"
      "  --max-boxes N     boxes opened per chunk (6000 a thread, at least\n"
      "                    20000); shortens the chunk\n"
      "                    when it bites, about 31 kB a box\n"
      "  --summation-only  skip profile fitting\n"
      "  --no-mask-neighbours  leave each reflection's neighbours in its\n"
      "                    background: by default, their foregrounds are\n"
      "                    masked out of it, any lattice's, as DIALS's\n"
      "                    3d_threaded integrator does\n"
      "  --no-fit-overlaps  fit each reflection alone: by default, those\n"
      "                    whose foregrounds overlap, of any lattice, are\n"
      "                    profile fitted together, each its own profile, the\n"
      "                    shared pixels apportioned between them, and their\n"
      "                    summed intensities corrected (docs/integration.md)\n"
      "  --fit-overlaps    the default, as above: accepted, for what asks for "
      "it\n"
      "  --each-alone      the lattices of a sweep a run each, reading its\n"
      "                    images once a lattice, rather than in one pass\n"
      "  --two-pass        read the images twice, to learn and then to fit, "
      "as\n"
      "                    before one pass; the same answer, byte for byte\n"
      "  --one-pass        one pass whatever its memory: by default two are\n"
      "                    taken when one would need more than the budget\n"
      "  --max-memory GB   that budget (three-quarters of the machine's\n"
      "                    memory, or of a container's or job's limit if\n"
      "                    smaller)\n"
      "  -g, --gpu         profile fitting on the GPU, in single precision; "
      "the\n"
      "                    CPU's is in double. One pass only\n"
      "  --gpu-emulate     the same single-precision fitting on the CPU, for\n"
      "                    testing without a device\n"
      "  --grid-points N   the profile grid is 2N+1 a side (6)\n"
      "  --subdivisions N  pixel subdivisions per axis (5, as Kabsch uses)\n"
      "  --regions N       detector divided N by N for reference profiles (3)\n"
      "  --scan-blocks N   the scan divided N ways as well (one per 10 "
      "degrees)\n"
      "  --reference-signal S   learn from reflections above S sigma (10)\n"
      "  --least-measured F  a fit needs this fraction of the reflection to\n"
      "                    have been recorded (0.6); below it the intensity "
      "is\n"
      "                    written but not flagged as fitted\n"
      "  --save-profiles F the learned reference profiles, as text; several\n"
      "                    sweeps a file each, F_0, F_1 before F's extension\n"
      "  --timing          where the time went, by phase\n",
      program);
}

//: One frame, decompressed into counts.
struct Frame {
  std::vector<std::int32_t> pixels;
  std::size_t fast = 0;
  std::size_t slow = 0;
};

} // namespace

int run_integrate(int argc, char **argv);

// Integrate; refine against the centres that integration measured; integrate
// again with the refined models. Composed of whole runs of this program rather
// than of a function, because the integration is still one body in
// run_integrate: the models are written to --output-expt between the two, and
// the second run reads them as any later program would.
std::int32_t
integrate_with_postrefinement(const Arguments &args, const char *program,
                              const std::set<std::string> &takes_value) {
  // The result where the user asked (docs/rflx.md); the first run's, and the
  // post-refined models between the two runs, beside it, removed at the end.
  const rflx::Outputs outputs = rflx::outputs(args, "integrated");
  const std::string base = outputs.rflx.empty() ? outputs.refl : outputs.rflx;
  const std::string first_refl = base + ".before-postrefinement.refl";
  const std::string first_expt = base + ".before-postrefinement.expt";
  const std::string post_expt = base + ".postrefined.expt";
  std::size_t points = 0;
  if (args.has("--postrefine-points")) {
    const double n = args.number("--postrefine-points", 0.0);
    if (!(n >= 2.0)) {
      mxi::eprint("mxi integrate: --postrefine-points needs at least 2\n");
      return 2;
    }
    points = static_cast<std::size_t>(n);
  }

  // A command line for one run: this one's options, less those that belong to
  // the post-refinement, with its own models and output. The first run keeps no
  // shoeboxes or profiles, since only the second run's are the result.
  const auto command = [&](const std::string &expt, bool first) {
    std::vector<std::string> words = {program, expt};
    if (args.positional.size() == 2)
      words.push_back(args.positional[1]);
    for (const auto &[flag, value] : args.options) {
      if (flag == "--postrefine" || flag == "--postrefine-points" ||
          flag == "--output-expt" || flag == "-o")
        continue;
      if (first && (flag == "--save-shoeboxes" || flag == "--save-profiles"))
        continue;
      pass_on(words, flag, value, takes_value);
    }
    // The first run writes the pair beside the result, removed; the second the
    // result, as asked: the .rflx, or the pair -- its models now carrying the
    // profile model it used.
    if (first) {
      words.insert(words.end(),
                   {"-o", first_refl, "--output-expt", first_expt});
    } else if (!outputs.rflx.empty()) {
      words.insert(words.end(), {"-o", outputs.rflx});
    } else {
      words.insert(words.end(),
                   {"-o", outputs.refl, "--output-expt", outputs.expt});
    }
    return words;
  };
  const auto run = [](std::vector<std::string> words) {
    std::vector<char *> argv;
    for (std::string &w : words)
      argv.push_back(w.data());
    argv.push_back(nullptr);
    return run_integrate(static_cast<std::int32_t>(words.size()), argv.data());
  };

  mxi::print("Integrating with the models as given, then refining against the "
             "centres that measures, then integrating again\n\n");
  mxi::print("=== Integration with the models as given ===\n");
  std::int32_t status = run(command(args.positional[0], true));
  if (status != 0)
    return status;

  try {
    ExperimentList experiments = read_experiments(args.positional[0]);
    const Table first = read_reflections(first_refl);
    const PostrefineResult result = postrefine(experiments, first, points);
    mxi::print("\n=== Post-refinement ===\n");
    mxi::print(
        "Refining against %zu of the %zu integrated reflections: summed, "
        "and with a centre of mass\n",
        result.selected, result.candidates);
    const RefineResult &st = result.refinement.static_pass;
    const RefineResult &sv = result.refinement.varying_pass;
    if (st.n_used == 0) {
      mxi::eprint("mxi integrate: post-refinement fitted nothing, so there "
                  "is nothing to integrate again with\n");
      std::remove(first_refl.c_str());
      std::remove(first_expt.c_str());
      return 1;
    }
    mxi::print(
        "  scan-static:  %3zu parameters, %zu reflections, RMSD %.4f px, "
        "%.4f px, %.4f images\n",
        st.n_parameters, st.n_used, st.rmsd_x, st.rmsd_y, st.rmsd_z);
    if (result.refinement.varied) {
      mxi::print(
          "  scan-varying: %3zu parameters, %zu reflections, RMSD %.4f px, "
          "%.4f px, %.4f images; %zu control points, the detector held\n",
          sv.n_parameters, sv.n_used, sv.rmsd_x, sv.rmsd_y, sv.rmsd_z,
          experiments[0].crystal ? experiments[0].crystal->A_points.size() : 0);
    }
    write_experiments(post_expt, experiments);
    mxi::print("Post-refined models written for the second integration\n\n");
  } catch (const std::exception &error) {
    mxi::eprint("mxi integrate: post-refinement: %s\n", error.what());
    std::remove(first_refl.c_str());
    std::remove(first_expt.c_str());
    std::remove(post_expt.c_str());
    return 1;
  }
  std::remove(first_refl.c_str());
  std::remove(first_expt.c_str());

  mxi::print("=== Integration with the post-refined models ===\n");
  status = run(command(post_expt, false));
  std::remove(post_expt.c_str());
  return status;
}

// Several sweeps, as DIALS integrates them: each experiment alone -- a list of
// one, and the reflections indexed to it -- in a whole run of this program,
// --postrefine and all, then the tables joined, each row with its
// experiment's index as its id, and the experiments, each with its own profile
// model. A list of one never comes here, so one sweep is integrated as it
// always was.
// Several sweeps: each integrated in a run of its own -- its lattices in one
// pass over its images, its own crystal-less experiment carried through
// (docs/multi-lattice.md, stage 2) -- and the runs joined, in the order the
// list had its experiments. A sweep of one lattice is the run it always was.
std::int32_t integrate_sweeps(const Arguments &args, const char *program,
                              const std::set<std::string> &takes_value,
                              const json::Value &document) {
  const rflx::Outputs outputs = rflx::outputs(args, "integrated");
  const std::string base = outputs.rflx.empty() ? outputs.refl : outputs.rflx;
  const json::Array &experiments =
      document.as_object().at("experiment").as_array();
  const std::size_t n = experiments.size();
  const bool has_refl = args.positional.size() == 2;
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
    return run_integrate(static_cast<std::int32_t>(words.size()), argv.data());
  };
  const auto profiles_of = [](const std::string &path, std::size_t sweep) {
    const std::size_t slash = path.find_last_of('/');
    const std::size_t dot = path.find_last_of('.');
    const bool has_ext =
        dot != std::string::npos && (slash == std::string::npos || dot > slash);
    return has_ext ? path.substr(0, dot) + "_" + std::to_string(sweep) +
                         path.substr(dot)
                   : path + "_" + std::to_string(sweep);
  };
  try {
    // The sweeps: experiments on one image set and one scan, in the order
    // first met.
    std::vector<std::pair<std::int64_t, std::int64_t>> keys;
    std::vector<std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < n; ++i) {
      const json::Value &set = experiments[i]["imageset"];
      const json::Value &scan = experiments[i]["scan"];
      const std::int64_t own = -1 - static_cast<std::int64_t>(i);
      const std::pair<std::int64_t, std::int64_t> key{
          set.is_number() ? static_cast<std::int64_t>(set.as_number()) : own,
          scan.is_number() ? static_cast<std::int64_t>(scan.as_number()) : own};
      std::size_t g = 0;
      while (g < keys.size() && keys[g] != key)
        ++g;
      if (g == keys.size()) {
        keys.push_back(key);
        groups.emplace_back();
      }
      groups[g].push_back(i);
    }
    Table indexed;
    if (has_refl) {
      indexed = read_reflections(args.positional[1]);
      if (!indexed.has("id")) {
        mxi::eprint("mxi integrate: %s has no id column, so which of the %zu "
                    "experiments each reflection belongs to is not known\n",
                    args.positional[1].c_str(), n);
        return 1;
      }
    }
    mxi::print("Integrating %zu experiments, a sweep at a time -- %zu "
               "sweeps -- into one table\n",
               n, groups.size());
    std::vector<Table> tables;
    std::vector<json::Value> lists;
    std::vector<std::size_t> order; // the whole index of each joined entry
    for (std::size_t g = 0; g < groups.size(); ++g) {
      const std::vector<std::size_t> &members = groups[g];
      const std::string stem = base + ".sweep" + std::to_string(g);
      const std::string in_expt = stem + ".in.expt",
                        in_refl = stem + ".in.refl";
      const std::string got_expt = stem + ".expt", got_refl = stem + ".refl";
      made.insert(made.end(), {in_expt, in_refl, got_expt, got_refl});
      // Its experiments as one list, the models they share one again.
      std::vector<json::Value> slices;
      for (std::size_t i : members)
        slices.push_back(slice_experiment_list(document, i));
      json::Value own = join_experiment_lists(slices);
      for (const char *kind :
           {"beam", "detector", "goniometer", "scan", "imageset"})
        share_identical(&own, kind);
      json::dump_file(in_expt, own);
      if (has_refl) {
        const Column &id = indexed.at("id");
        std::vector<std::size_t> rows;
        std::vector<std::int64_t> renumber(n, -1);
        for (std::size_t k = 0; k < members.size(); ++k)
          renumber[members[k]] = static_cast<std::int64_t>(k);
        for (std::size_t r = 0; r < indexed.nrows; ++r) {
          const std::int64_t i = id.integer(r);
          if (i >= 0 && static_cast<std::size_t>(i) < n &&
              renumber[static_cast<std::size_t>(i)] >= 0)
            rows.push_back(r);
        }
        Table part = select_rows_with_shoeboxes(indexed, rows);
        Column &ids = part.modify_int_column("id", "int", 1);
        for (std::int64_t &i : ids.ints)
          i = renumber[static_cast<std::size_t>(i)];
        part.identifiers.clear();
        for (std::size_t k = 0; k < members.size(); ++k) {
          const json::Value &ident = experiments[members[k]]["identifier"];
          if (ident.is_string())
            part.identifiers[k] = ident.as_string();
        }
        write_reflections(in_refl, part);
      }
      std::vector<std::string> words = {program, in_expt};
      if (has_refl)
        words.push_back(in_refl);
      for (const auto &[flag, value] : args.options) {
        if (flag == "-o" || flag == "--output-expt")
          continue;
        if (flag == "--save-profiles") {
          words.push_back(flag);
          words.push_back(profiles_of(value, g));
        } else {
          pass_on(words, flag, value, takes_value);
        }
      }
      words.insert(words.end(),
                   {"-o", got_refl, "--output-expt", got_expt, "--sweep-run"});
      mxi::print("\n=== Sweep %zu of %zu: experiment%s", g + 1, groups.size(),
                 members.size() == 1 ? "" : "s");
      for (std::size_t i : members)
        mxi::print(" %zu", i);
      mxi::print(" ===\n");
      mxi::flush();
      const std::int32_t status = run(words);
      if (status != 0) {
        tidy();
        return status;
      }
      Table got = read_reflections(got_refl);
      Column &ids = got.modify_int_column("id", "int", 1);
      for (std::int64_t &i : ids.ints)
        i = static_cast<std::int64_t>(members.at(static_cast<std::size_t>(i)));
      tables.push_back(std::move(got));
      lists.push_back(read_experiment_document(got_expt));
      order.insert(order.end(), members.begin(), members.end());
    }
    // Joined, then each experiment back in its place in the list.
    json::Value joined_expt = join_experiment_lists(lists);
    {
      json::Object o = joined_expt.as_object();
      const json::Array entries = o.at("experiment").as_array();
      json::Array placed(entries.size());
      for (std::size_t p = 0; p < entries.size(); ++p)
        placed.at(order.at(p)) = entries[p];
      o["experiment"] = json::Value(std::move(placed));
      joined_expt = json::Value(std::move(o));
    }
    bool shared = true;
    for (const json::Value &x : experiments)
      shared =
          shared && x["crystal"].is_number() &&
          x["crystal"].as_number() == experiments[0]["crystal"].as_number();
    if (shared)
      share_identical(&joined_expt, "crystal");
    for (const char *kind :
         {"beam", "detector", "goniometer", "scan", "imageset"})
      share_identical(&joined_expt, kind);
    // Each row on its experiment's image set as the joined list numbers it.
    for (Table &t : tables) {
      if (!t.has("imageset_id"))
        continue;
      const Column &id = t.at("id");
      Column &imagesets = t.modify_int_column("imageset_id", "int", 1);
      for (std::size_t r = 0; r < t.nrows; ++r) {
        const json::Value &set = joined_expt["experiment"].as_array().at(
            static_cast<std::size_t>(id.integer(r)))["imageset"];
        imagesets.ints[r] =
            set.is_number() ? static_cast<std::int64_t>(set.as_number()) : 0;
      }
    }
    Table joined = concat_rows_with_shoeboxes(tables);
    joined.identifiers.clear();
    for (std::size_t i = 0; i < n; ++i) {
      const json::Value &ident =
          joined_expt["experiment"].as_array()[i]["identifier"];
      if (ident.is_string())
        joined.identifiers[i] = ident.as_string();
    }
    const json::Value joined_document =
        joined_summary(args.positional[0], joined, tables);
    rflx::write_outputs(outputs, &joined_expt, &joined, "mxi_integrate",
                        &joined_document);
    tidy();
    mxi::print("\n");
    for (std::size_t g = 0; g < groups.size(); ++g)
      mxi::print("  sweep %zu: %zu reflections\n", g, tables[g].nrows);
    mxi::print(
        "Wrote %zu reflections of %zu experiments, and the models, to %s\n",
        joined.nrows, n, rflx::describe(outputs).c_str());
    return 0;
  } catch (const std::exception &error) {
    mxi::eprint("mxi integrate: %s\n", error.what());
    tidy();
    return 1;
  }
}

std::int32_t integrate_several(const Arguments &args, const char *program,
                               const std::set<std::string> &takes_value,
                               const json::Value &document) {
  // --save-profiles: each sweep learns its own reference profiles, so each
  // writes its own file, its index before the extension -- profiles.txt as
  // profiles_0.txt, profiles_1.txt.
  const auto profiles_of = [](const std::string &path, std::size_t sweep) {
    const std::size_t slash = path.find_last_of('/');
    const std::size_t dot = path.find_last_of('.');
    const bool has_ext =
        dot != std::string::npos && (slash == std::string::npos || dot > slash);
    return has_ext ? path.substr(0, dot) + "_" + std::to_string(sweep) +
                         path.substr(dot)
                   : path + "_" + std::to_string(sweep);
  };
  // The result where the user asked (docs/rflx.md); each sweep's files beside
  // it, removed at the end.
  const rflx::Outputs outputs = rflx::outputs(args, "integrated");
  const std::string base = outputs.rflx.empty() ? outputs.refl : outputs.rflx;
  const json::Array &experiments =
      document.as_object().at("experiment").as_array();
  const std::size_t n = experiments.size();
  const bool has_refl = args.positional.size() == 2;

  std::vector<std::string> made; // the temporary files, removed at the end
  const auto tidy = [&] {
    for (const std::string &f : made)
      std::remove(f.c_str());
  };
  const auto run = [](std::vector<std::string> words) {
    std::vector<char *> argv;
    for (std::string &w : words)
      argv.push_back(w.data());
    argv.push_back(nullptr);
    return run_integrate(static_cast<std::int32_t>(words.size()), argv.data());
  };

  try {
    Table indexed;
    if (has_refl) {
      indexed = read_reflections(args.positional[1]);
      if (!indexed.has("id")) {
        mxi::eprint("mxi integrate: %s has no id column, so which of the %zu "
                    "sweeps each reflection belongs to is not known\n",
                    args.positional[1].c_str(), n);
        return 1;
      }
    }
    mxi::print("Integrating %zu experiments, each alone, into one table\n", n);
    // Each experiment's inputs: its slice of the list, its own reflections,
    // the options it is to be run with.
    std::vector<std::string> stems(n), identifiers(n);
    std::vector<std::vector<std::string>> base_words(n);
    for (std::size_t i = 0; i < n; ++i) {
      stems[i] = base + ".sweep" + std::to_string(i);
      const std::string in_expt = stems[i] + ".in.expt";
      const std::string in_refl = stems[i] + ".in.refl";
      made.insert(made.end(),
                  {in_expt, in_refl, stems[i] + ".refl", stems[i] + ".expt"});
      json::dump_file(in_expt, slice_experiment_list(document, i));
      const json::Value &ident = experiments[i]["identifier"];
      identifiers[i] = ident.is_string() ? ident.as_string() : std::string();
      if (has_refl) {
        const Column &id = indexed.at("id");
        std::vector<std::size_t> rows;
        for (std::size_t r = 0; r < indexed.nrows; ++r)
          if (id.integer(r) == static_cast<std::int64_t>(i))
            rows.push_back(r);
        Table part = select_rows_with_shoeboxes(indexed, rows);
        Column &own = part.modify_int_column("id", "int", 1);
        std::fill(own.ints.begin(), own.ints.end(), 0);
        part.identifiers.clear();
        if (!identifiers[i].empty())
          part.identifiers[0] = identifiers[i];
        write_reflections(in_refl, part);
      }
      base_words[i] = {program, in_expt};
      if (has_refl)
        base_words[i].push_back(in_refl);
      for (const auto &[flag, value] : args.options) {
        if (flag == "-o" || flag == "--output-expt")
          continue;
        if (flag == "--save-profiles") {
          base_words[i].push_back(flag);
          base_words[i].push_back(profiles_of(value, i));
          continue;
        }
        pass_on(base_words[i], flag, value, takes_value);
      }
    }

    // The lattices of one sweep: experiments on the same images
    // (docs/multi-lattice.md). Each is integrated with the others' reflections
    // masked out of its backgrounds, so each needs the others' profile models
    // first: estimated, each from its own spots, before an image is read.
    // Same images: the same image set and the same scan -- a sweep split in
    // two shares its image set and not its scan, and its halves are not each
    // other's neighbours.
    std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::size_t>>
        on_imageset;
    for (std::size_t i = 0; i < n; ++i) {
      const json::Value &set = experiments[i]["imageset"];
      const json::Value &scan = experiments[i]["scan"];
      const std::int64_t own = -1 - static_cast<std::int64_t>(i);
      on_imageset[{set.is_number() ? static_cast<std::int64_t>(set.as_number())
                                   : own,
                   scan.is_number()
                       ? static_cast<std::int64_t>(scan.as_number())
                       : own}]
          .push_back(i);
    }
    std::vector<json::Value> profiled(n);
    const bool masking = !args.has("--no-mask-neighbours");
    for (const auto &[set, members] : on_imageset) {
      if (members.size() < 2 || !masking)
        continue;
      for (std::size_t i : members) {
        const std::string out = stems[i] + ".profile.expt";
        made.push_back(out);
        std::vector<std::string> words = base_words[i];
        words.insert(words.end(), {"--profile-only", "--output-expt", out});
        mxi::print("\n=== Lattice %zu's profile model ===\n", i + 1);
        mxi::flush();
        const std::int32_t status = run(words);
        if (status != 0) {
          tidy();
          return status;
        }
        profiled[i] = read_experiment_document(out);
      }
    }

    std::vector<Table> tables;
    std::vector<json::Value> lists;
    for (std::size_t i = 0; i < n; ++i) {
      std::vector<std::string> words = base_words[i];
      // The other lattices on this one's image set, with their profile models.
      std::vector<json::Value> neighbours;
      for (const auto &[set, members] : on_imageset)
        for (std::size_t j : members)
          if (j != i && profiled[j].is_object() &&
              std::find(members.begin(), members.end(), i) != members.end())
            neighbours.push_back(profiled[j]);
      if (!neighbours.empty()) {
        const std::string others = stems[i] + ".others.expt";
        made.push_back(others);
        json::dump_file(others, join_experiment_lists(neighbours));
        words.insert(words.end(), {"--mask-also", others});
      }
      const std::string got_refl = stems[i] + ".refl";
      const std::string got_expt = stems[i] + ".expt";
      words.insert(words.end(),
                   {"-o", got_refl, "--output-expt", got_expt, "--sweep-run"});
      mxi::print("\n=== Experiment %zu of %zu ===\n", i + 1, n);
      mxi::flush();
      const std::int32_t status = run(words);
      if (status != 0) {
        tidy();
        return status;
      }
      Table got = read_reflections(got_refl);
      Column &id = got.modify_int_column("id", "int", 1);
      std::fill(id.ints.begin(), id.ints.end(), static_cast<std::int64_t>(i));
      got.identifiers.clear();
      if (!identifiers[i].empty())
        got.identifiers[i] = identifiers[i];
      tables.push_back(std::move(got));
      lists.push_back(read_experiment_document(got_expt));
    }
    // One crystal, shared, if the sweeps came in sharing one and none changed
    // it -- as without --postrefine none does: each sweep's list carried a
    // copy, and DIALS writes it once. Postrefined, they may differ, and stay
    // apart.
    json::Value joined_expt = join_experiment_lists(lists);
    bool shared = true;
    for (const json::Value &x : experiments)
      shared =
          shared && x["crystal"].is_number() &&
          x["crystal"].as_number() == experiments[0]["crystal"].as_number();
    if (shared)
      share_identical(&joined_expt, "crystal");
    // And every model that is the same, one again: each experiment's run
    // wrote its own copy, so the lattices of a sweep came back with a detector
    // and an imageset each (docs/multi-lattice.md). Sweeps whose detector
    // moved keep theirs apart, being different. Each experiment keeps its own
    // profile model.
    for (const char *kind :
         {"beam", "detector", "goniometer", "scan", "imageset"})
      share_identical(&joined_expt, kind);
    // Each experiment's reflections on its image set as the joined list
    // numbers it, after the sharing: numbered before, a sweep's second
    // lattice's spots named an image set the sharing had removed.
    for (std::size_t i = 0; i < n; ++i) {
      if (!tables[i].has("imageset_id"))
        continue;
      const json::Value &set =
          joined_expt["experiment"].as_array().at(i)["imageset"];
      Column &imagesets = tables[i].modify_int_column("imageset_id", "int", 1);
      std::fill(imagesets.ints.begin(), imagesets.ints.end(),
                set.is_number() ? static_cast<std::int64_t>(set.as_number())
                                : 0);
    }
    const Table joined = concat_rows_with_shoeboxes(tables);
    const json::Value joined_document =
        joined_summary(args.positional[0], joined, tables);
    rflx::write_outputs(outputs, &joined_expt, &joined, "mxi_integrate",
                        &joined_document);
    tidy();
    mxi::print("\n");
    for (std::size_t i = 0; i < n; ++i)
      mxi::print("  experiment %zu: %zu reflections\n", i, tables[i].nrows);
    mxi::print(
        "Wrote %zu reflections of %zu experiments, and the models, to %s\n",
        joined.nrows, n, rflx::describe(outputs).c_str());
    return 0;
  } catch (const std::exception &error) {
    mxi::eprint("mxi integrate: %s\n", error.what());
    tidy();
    return 1;
  }
}

int run_integrate(int argc, char **argv) {
  const std::set<std::string> known = {
      "-o",
      "--verbose",
      "--progress-from",
      "--least-variance",
      "--weight-floor",
      "--sigma-b",
      "--sigma-m",
      "--sigma-m-estimator",
      "--n-sigma",
      "--box-scale",
      "--foreground",
      "--d-min",
      "--d-max",
      "--first-image",
      "--last-image",
      "--gain",
      "--save-shoeboxes",
      "--images",
      "--timing",
      "--threads",
      "--window",
      "--max-boxes",
      "--grid-points",
      "--subdivisions",
      "--regions",
      "--scan-blocks",
      "--reference-signal",
      "--summation-only",
      "--save-background-parameters",
      "--two-pass",
      "--one-pass",
      "--max-memory",
      "--no-mask-neighbours",
      "--fit-overlaps",
      "--no-fit-overlaps",
      "--profile-only",
      "--each-alone",
      "--sweep-run", // internal: one of several
      "--mask-also",
      "-g",
      "--gpu",
      "--gpu-emulate",
      "--save-profiles",
      "--min-zeta",
      "--least-measured",
      "--postrefine",
      "--postrefine-points",
      "--output-expt"};
  std::set<std::string> takes_value = known;
  takes_value.erase("--save-shoeboxes");
  takes_value.erase("--timing");
  takes_value.erase("--summation-only");
  takes_value.erase("--save-background-parameters");
  takes_value.erase("--two-pass");
  takes_value.erase("--one-pass");
  takes_value.erase("--no-mask-neighbours");
  takes_value.erase("--fit-overlaps");
  takes_value.erase("--no-fit-overlaps");
  takes_value.erase("--profile-only");
  takes_value.erase("--each-alone");
  takes_value.erase("--sweep-run");
  takes_value.erase("-g");
  takes_value.erase("--gpu");
  takes_value.erase("--gpu-emulate");
  takes_value.erase("--verbose");
  takes_value.erase("--postrefine");
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  set_verbose(args.has("--verbose"));
  if (args.has("--least-variance"))
    set_least_variance(args.number("--least-variance", 0.001));
  if (args.has("--weight-floor"))
    set_weight_floor(args.number("--weight-floor", 0.05));
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  if (args.help) {
    usage(argv[0]);
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi integrate: %s\n", args.error.c_str());
    return 2;
  }
  if (args.positional.empty() || args.positional.size() > 2) {
    mxi::eprint("mxi integrate: expected a .rflx, or an .expt and "
                "optionally a .refl of indexed reflections\n");
    usage(argv[0]);
    return 2;
  }
  const std::string strong_path =
      args.positional.size() == 2 ? args.positional[1] : std::string();

  // Several sweeps: each integrated alone, then joined.
  {
    json::Value document;
    try {
      document = read_experiment_document(args.positional[0]);
    } catch (const std::exception &) {
      // Read again below, where a bad file is reported as it always was.
    }
    // The lattices of one sweep -- every experiment on the same image set
    // and the same scan -- in one pass over its images, each with its own
    // profile model and reference profiles, each masking the others
    // (docs/multi-lattice.md); --each-alone integrates them a run each, as
    // several sweeps are. Postrefined, a run each.
    bool one_sweep = false;
    if (document.is_object() && document["experiment"].is_array() &&
        document["experiment"].as_array().size() > 1) {
      one_sweep = !args.has("--each-alone") && !args.has("--postrefine");
      const json::Value &first = document["experiment"].as_array()[0];
      for (const json::Value &x : document["experiment"].as_array())
        one_sweep =
            one_sweep && x["imageset"].is_number() && x["scan"].is_number() &&
            x["imageset"].as_number() == first["imageset"].as_number() &&
            x["scan"].as_number() == first["scan"].as_number();
      if (!one_sweep) {
        // A run an experiment, asked for or postrefined: each lattice alone.
        // Otherwise a run a sweep, its lattices in one pass, its own
        // crystal-less experiment carried through.
        if (args.has("--each-alone") || args.has("--postrefine")) {
          for (const json::Value &x : document["experiment"].as_array())
            if (!x["crystal"].is_number()) {
              mxi::eprint("mxi integrate: a run an experiment cannot take a "
                          "crystal-less one: without --each-alone or "
                          "--postrefine, a run a sweep carries it\n");
              return 1;
            }
          return integrate_several(args, argv[0], takes_value, document);
        }
        return integrate_sweeps(args, argv[0], takes_value, document);
      }
    }
  }
  if (args.has("--postrefine"))
    return integrate_with_postrefinement(args, argv[0], takes_value);
  // Refused rather than ignored: a run that silently drops an option has used
  // settings nobody chose.
  for (const char *needs : {"--postrefine-points"}) {
    if (args.has(needs)) {
      mxi::eprint("mxi integrate: %s is for --postrefine\n", needs);
      return 2;
    }
  }

  try {
    const double t_start = now_wall();
    double t_profile = 0.0, t_predict = 0.0, t_boxes = 0.0;
    double t_fetch = 0.0, t_decompress = 0.0, t_fill = 0.0, t_open = 0.0;
    double t_build = 0.0, t_mark = 0.0; // opening's two parts, wall
    double t_region = 0.0;
    double t_integrate = 0.0, t_write = 0.0;
    // Between the boxes and the first chunk -- overlapping foregrounds found
    // and grouped, the chunks planned -- and between the last chunk and the
    // writing -- the columns filled, the summaries made: neither had been
    // timed, a third of 11.8 s on a GH200 (Graeme, 14 November).
    double t_plan = 0.0, t_summary = 0.0;
    // Its parts, for the table (Graeme's M4 Max: 0.73 s, the parts unknown).
    double t_plan_sort = 0.0, t_plan_tiles = 0.0, t_plan_look = 0.0,
           t_plan_meet = 0.0, t_plan_groups = 0.0;
    // And the profile model's (0.97 s on the M4 Max, 1.6 on the GH200).
    double t_model_read = 0.0, t_model_select = 0.0, t_model_b = 0.0,
           t_model_m = 0.0;
    // And the chunk loop's own wall, to show what of it no phase inside it
    // measured (on the planted series a third: the image file opened, the
    // threads started, the boxes moved between the passes).
    double t_loop = 0.0;

    // The lattices integrated; the sweep's own crystal-less experiment
    // carried through (docs/multi-lattice.md, stage 2).
    const ExperimentList whole = read_experiments(args.positional[0]);
    const Lattices views = lattices_of(whole);
    const ExperimentList experiments = views.list;
    // A lattice's place in the whole list: its id, in what is read and written.
    const auto whole_id = [&](std::size_t lattice) {
      return static_cast<std::int64_t>(
          views.any_crystal_less() ? views.position[lattice] : lattice);
    };
    if (experiments.size() == 0) {
      mxi::eprint(whole.size() == 0
                      ? "mxi integrate: no experiments\n"
                      : "mxi integrate: no lattices: index first\n");
      return 1;
    }
    const Experiment &e = experiments[0];
    const Panel &panel = e.detector[0];

    const double t_profile_start = now_wall();
    MaskOptions mask_options;
    mask_options.box_scale = args.number("--box-scale", 2.0);
    // The foreground's shape: DIALS's rule by default (mask.hh, kDials).
    {
      const std::string shape = args.value("--foreground", "dials");
      if (shape != "dials" && shape != "box" && shape != "ellipsoid") {
        mxi::eprint("mxi integrate: --foreground is dials, box or ellipsoid\n");
        return 2;
      }
      mask_options.shape = shape == "dials"       ? RegionShape::kDials
                           : shape == "ellipsoid" ? RegionShape::kEllipsoid
                                                  : RegionShape::kBox;
    }
    // How near the rotation axis a reflection may be and still be integrated.
    //
    // This is the lever on the near-axis reflections, and they are worth a
    // word. A reflection's extent in phi is n_sigma sigma_m / |zeta|, so at the
    // default cut of 0.05 a box is forty images deep and its foreground is two
    // thousand voxels of which a handful hold the reflection. Those are the
    // whole of the summation disagreement with DIALS: setting them aside takes
    // the correlation from 0.939 to 1.000.
    //
    // They also cost time twice over, since a window has to read every frame
    // its longest reflection reaches, which is what drives the re-read rate.
    mask_options.min_zeta = args.number("--min-zeta", 0.05);

    // The profile model, in order of preference: what the command line says,
    // then what this package estimates from the strong spots, then what the
    // .expt was carrying. Estimating is the default because the numbers should
    // not have to be carried by hand between two programs, and because these
    // estimates are the ones the rest of this package was measured with.
    double sigma_b = args.number("--sigma-b", 0.0);
    double sigma_m = args.number("--sigma-m", 0.0);
    // sigma_m by the counts-weighted likelihood (dials's `extended`), or each
    // image with foreground counted once (`basic`); see reflecting_range.
    const std::string sigma_m_estimator =
        args.value("--sigma-m-estimator", "extended");
    if (sigma_m_estimator != "basic" && sigma_m_estimator != "extended") {
      mxi::eprint("mxi integrate: --sigma-m-estimator is basic or extended\n");
      return 2;
    }
    const bool sigma_m_weighted = sigma_m_estimator == "extended";
    double n_sigma = args.number("--n-sigma", 0.0);
    const char *source = "the command line";
    // Each lattice's profile model, from its own spots (docs/multi-lattice.md):
    // the experiments of one sweep integrated together, each its own. One
    // lattice, as before. The command line's numbers hold for every lattice;
    // the .expt's profile block, one for the list, likewise.
    const std::size_t n_lattices = experiments.size();
    std::vector<MaskOptions> lattice_masks(n_lattices, mask_options);
    std::vector<const char *> sources(n_lattices, source);
    {
      std::optional<Table> strong;
      std::vector<Shoebox> strong_boxes;
      const double given_b = sigma_b, given_m = sigma_m;
      for (std::size_t l = 0; l < n_lattices; ++l) {
        const Experiment &le = experiments[l];
        double lb = given_b, lm = given_m;
        if ((!(lb > 0.0) || !(lm > 0.0)) && !strong_path.empty()) {
          if (!strong) {
            const double t_read_start = now_wall();
            strong = read_reflections(strong_path);
            strong_boxes = decode_shoeboxes(*strong);
            t_model_read += now_wall() - t_read_start;
            if (strong_boxes.empty()) {
              mxi::eprint("mxi integrate: %s has no shoeboxes, so the profile "
                          "model cannot be estimated from it\n",
                          strong_path.c_str());
              return 1;
            }
            // The profile model needs INDEXED spots -- each spot's predicted
            // diffracted beam -- and a spot finder's strong.refl has none.
            // Said in those terms, because "no column 's1'" is true and names
            // nothing a user can do.
            if (!strong->has("s1") || !strong->has("xyzcal.mm")) {
              mxi::eprint(
                  "mxi integrate: %s has no predictions for its spots, so the "
                  "profile model cannot be estimated from it. Give the "
                  "refined or indexed reflections (refined.refl), not the "
                  "spot finder's, or set --sigma-b and --sigma-m\n",
                  strong_path.c_str());
              return 1;
            }
          }
          const Column &s1_in = strong->at("s1");
          const Column &cal_in = strong->at("xyzcal.mm");
          const bool by_id =
              (n_lattices > 1 || views.any_crystal_less()) && strong->has("id");
          const double t_select_start = now_wall();
          std::vector<Shoebox> selected;
          std::vector<Vec3> beams;
          std::vector<RangeSample> samples;
          for (std::size_t i = 0; i < strong->nrows && i < strong_boxes.size();
               ++i) {
            if (by_id && strong->at("id").integer(i) != whole_id(l))
              continue;
            if (strong->has("flags") && (strong->at("flags").integer(i) &
                                         flag::kUsedInRefinement) == 0) {
              continue;
            }
            const Vec3 beam{s1_in.real(i, 0), s1_in.real(i, 1),
                            s1_in.real(i, 2)};
            // The same cut as integration's (--min-zeta): a spot integration
            // will refuse does not shape the profile model either.
            if (std::fabs(compute_zeta(le, beam)) < mask_options.min_zeta)
              continue;
            if (!has_prediction(*strong, i))
              continue;
            selected.push_back(strong_boxes[i]);
            beams.push_back(beam);
            for (const RangeSample &sample :
                 range_samples(le, strong_boxes[i], cal_in.real(i, 2),
                               compute_zeta(le, beam))) {
              samples.push_back(sample);
            }
          }
          const double t_b_start = now_wall();
          t_model_select += t_b_start - t_select_start;
          std::size_t used = 0;
          if (!(lb > 0.0))
            lb = beam_divergence(le, selected, beams, &used);
          const double t_m_start = now_wall();
          t_model_b += t_m_start - t_b_start;
          if (!(lm > 0.0)) {
            lm = reflecting_range(samples, Scan::radians(le.scan.osc_width),
                                  0.0, sigma_m_weighted);
          }
          t_model_m += now_wall() - t_m_start;
          // Which were estimated: a number given is not.
          sources[l] =
              given_b > 0.0
                  ? "sigma_b given, sigma_m estimated from the indexed "
                    "spots"
              : given_m > 0.0 ? "sigma_b estimated from the indexed "
                                "spots, sigma_m given"
                              : "estimated from the indexed spots";
        }
        double ln = n_sigma;
        if ((!(lb > 0.0) || !(lm > 0.0)) && experiments.profile.present) {
          if (!(lb > 0.0))
            lb = experiments.profile.sigma_b;
          if (!(lm > 0.0))
            lm = experiments.profile.sigma_m;
          if (!(ln > 0.0))
            ln = experiments.profile.n_sigma;
          sources[l] = "the profile block of the .expt";
        }
        if (!(lb > 0.0) || !(lm > 0.0)) {
          mxi::eprint("mxi integrate: no profile model. Give mxi refine's "
                      ".rflx, or a .refl of strong spots with shoeboxes, to "
                      "estimate it from; or --sigma-b and --sigma-m; or an "
                      "experiment list that carries a profile block.\n");
          return 1;
        }
        lattice_masks[l].sigma_d = lb;
        lattice_masks[l].sigma_m = lm;
        lattice_masks[l].n_sigma = ln > 0.0 ? ln : 3.0;
      }
    }
    // The first lattice's, as the one lattice's was: what the rest reads.
    mask_options = lattice_masks[0];
    sigma_b = mask_options.sigma_d;
    sigma_m = mask_options.sigma_m;
    source = sources[0];
    t_profile = now_wall() - t_profile_start;
    for (std::size_t l = 0; l < n_lattices; ++l) {
      if (n_lattices > 1)
        mxi::print("Lattice %zu: ", l + 1);
      mxi::print("Profile model: sigma_b %.4f deg, sigma_m %.4f deg (%s); "
                 "foreground to %.1f sigma\n",
                 lattice_masks[l].sigma_d, lattice_masks[l].sigma_m, sources[l],
                 lattice_masks[l].n_sigma);
    }
    // Internal, for the lattices of a sweep integrated each beside the others
    // (integrate_several): the profile model alone, written with the models,
    // before an image is read -- each lattice's, for the others to mask with.
    if (args.has("--profile-only")) {
      ExperimentList written = experiments;
      written.profile.present = true;
      written.profile.sigma_b = sigma_b;
      written.profile.sigma_m = sigma_m;
      written.profile.n_sigma = mask_options.n_sigma;
      write_experiments(args.value("--output-expt", "profile.expt"), written);
      return 0;
    }
    IntegrateOptions integrate_options;
    integrate_options.gain = args.number("--gain", 1.0);

    // The images. mxi::series::nxmx unpacks the NXmx virtual dataset so each
    // frame's compressed bytes can be read without HDF5's filter pipeline;
    // mxi::decompress::image then turns them into pixels.
    // Where the images are: the .expt says, and --images overrides it. The
    // experiment list already carries the path and being told it twice is how
    // the two come to disagree -- but a file moved since it was written needs
    // the override, so both exist and the program says which it used.
    std::string image_path = args.value("--images", "");
    const char *image_source = "--images";
    if (image_path.empty()) {
      image_path = experiments.image_template;
      image_source = "the .expt's imageset template";
      if (image_path.empty()) {
        mxi::eprint("mxi integrate: %s has no imageset template, so there is "
                    "nothing to read images from; give --images\n",
                    args.positional[0].c_str());
        return 1;
      }
      if (image_path.find('#') != std::string::npos) {
        mxi::eprint("mxi integrate: the imageset template is %s, which names "
                    "a numbered series rather than one file; give --images\n",
                    image_path.c_str());
        return 1;
      }
    }
    detail("Images: %s (from %s)\n", image_path.c_str(), image_source);

    std::unique_ptr<mxi::series::Series> images = mxi::series::nxmx(image_path);
    // A reader a worker, for this run's images only: made when a worker first
    // reads, used by one thread at a time (a call's workers are distinct), and
    // gone with the images. Once a thread_local, kept for the thread's life:
    // the calling thread, which works in every call and lives through every
    // sweep of a run, kept sweep 1's reader for sweeps 2, 3 and 4 -- read sweep
    // 1's pixels where its frames existed, and threw where they did not
    // (Graeme, four sweeps, 'frame ... outside every virtual mapping'
    // uncaught).
    std::vector<std::unique_ptr<mxi::series::Reader>> readers;
    // Each worker's compressed frame and decompressed pixels, kept for the
    // run, as series::Frame was made to be: a frame of a 16M detector is 36 or
    // 72 MB, past what glibc's malloc keeps, so a new one each frame was a new
    // mapping from the kernel, zero-filled page by page, then returned -- 38
    // million page faults integrating ferritin on a Ryzen 9950X, reading
    // frames 31 s against 6 on an M4 Max (Graeme, 13 November).
    std::vector<mxi::series::Frame> raw_frames;
    std::vector<std::vector<std::uint8_t>> frame_pixels;
    mxi::series::Info info;
    if (!images || !images->try_open(&info)) {
      mxi::eprint("mxi integrate: cannot open %s. If the data have moved "
                  "since the .expt was written, give --images\n",
                  image_path.c_str());
      return 1;
    }
    // The image set's untrusted regions (mxi_view), joined to the detector's
    // own mask before any reader is made: a voxel there is no measurement,
    // as a bad pixel's is.
    if (experiments.untrusted.is_array() &&
        !experiments.untrusted.as_array().empty()) {
      const std::vector<std::uint64_t> pixels =
          mxi::untrusted_pixels(experiments.untrusted, info.width, info.height);
      images->add_masked(pixels);
      mxi::print("Untrusted regions: %s, %zu pixels\n",
                 mxi::describe_untrusted(experiments.untrusted).c_str(),
                 pixels.size());
    }

    // -j/--threads, as every command takes it, or every core this job may
    // use (parallel.hh): for the frames, the prediction and the fits alike.
    const std::size_t workers = mxi::parallel_threads();

    PredictOptions predict_options;
    predict_options.d_min = args.number("--d-min", 0.0);
    const double d_max = args.number("--d-max", 0.0);
    // Prediction was 39.7 per cent of a large integration and all of it on one
    // thread. One unit of work per h, joined in h order, so the list is the
    // same whatever the thread count.
    predict_options.threads = workers;
    const double t_predict_start = now_wall();
    // Each lattice's, with its own crystal: the lattices of a sweep integrated
    // in one pass over its images (docs/multi-lattice.md).
    //
    // Past the ends of the scan too, as far as a box could reach back in
    // (prediction_padding): a reflection centred a little before the first
    // image still has its tail on it, a partial to measure, and was not
    // predicted at all. Those whose boxes do not reach are dropped below,
    // unremarked, and so are any beyond an end of --first-image and
    // --last-image that is not the scan's own, where a reflection belongs to
    // the slice its centre is in.
    std::vector<std::vector<Prediction>> lattice_predictions;
    for (std::size_t l = 0; l < n_lattices; ++l) {
      PredictOptions lattice_options = predict_options;
      lattice_options.padding =
          prediction_padding(lattice_masks[l], experiments[l].scan);
      lattice_predictions.push_back(predict(experiments[l], lattice_options));
    }
    t_predict = now_wall() - t_predict_start;
    // As frames' array indices, the scan's own by default: a scan from image
    // 151 begins at frame 150.
    const double first_image = args.number("--first-image", e.scan.z_first());
    const double last_image = args.number("--last-image", e.scan.z_last());
    // Whether a prediction is one of the padding's, centred outside the scan;
    // and whether it is outside the image range, unless it is one of the
    // padding's at an end of the range that is the scan's own.
    const auto padded = [](const Experiment &x, const Prediction &p) {
      return p.z < x.scan.z_first() || p.z > x.scan.z_last();
    };
    const auto out_of_range = [&](const Experiment &x, const Prediction &p) {
      if (p.z < first_image)
        return !(padded(x, p) && first_image <= x.scan.z_first());
      if (p.z > last_image)
        return !(padded(x, p) && last_image >= x.scan.z_last());
      return false;
    };
    {
      std::size_t total = 0;
      std::vector<std::size_t> in_scan(n_lattices, 0);
      for (std::size_t l = 0; l < n_lattices; ++l) {
        for (const Prediction &p : lattice_predictions[l])
          if (!padded(experiments[l], p))
            ++in_scan[l];
        total += in_scan[l];
      }
      mxi::print("Predicted %zu reflections", total);
      if (n_lattices > 1) {
        mxi::print(" of %zu lattices:", n_lattices);
        for (const std::size_t n : in_scan)
          mxi::print(" %zu", n);
      }
      mxi::print("\n");
    }

    // TWO PASSES, AND WHY
    //
    // Every shoebox cannot exist at once. Ten rotations of insulin is 7.4
    // million reflections and, at about 3500 voxels each, 233 GB of pixels. So
    // the first pass works out every bounding box and keeps nothing but the
    // box, and the second walks the scan in blocks of images, holding only the
    // shoeboxes of the block it is on.
    //
    // A reflection belongs to the block its FIRST image falls in, and a block
    // reads whatever frames its reflections span -- which is a few images past
    // its own end. Splitting a reflection across two blocks would integrate
    // half of it twice, so the blocks overlap in what they read and never in
    // what they own.
    struct Planned {
      const Prediction *prediction;
      std::int32_t bbox[6];
      std::uint32_t lattice = 0; //: its experiment in the list
    };
    const double t_boxes_start = now_wall();
    std::vector<Planned> planned;
    std::map<std::string, std::size_t> refused;
    std::size_t outside_range = 0, partials_outside = 0;
    for (std::size_t l = 0; l < n_lattices; ++l) {
      const Experiment &le = experiments[l];
      for (const Prediction &p : lattice_predictions[l]) {
        // The padding's are counted only when they are integrated: predicted
        // for the part of them inside the scan, which most have not.
        const bool outside = padded(le, p);
        if (out_of_range(le, p)) {
          if (!outside)
            ++outside_range;
          continue;
        }
        if (d_max > 0.0 && le.crystal &&
            resolution(*le.crystal, p.h, p.k, p.l) > d_max) {
          if (!outside)
            ++refused["lower resolution than --d-max"];
          continue;
        }
        Planned item;
        item.prediction = &p;
        item.lattice = static_cast<std::uint32_t>(l);
        BoxRejection why = BoxRejection::kNone;
        if (!integration_bbox(le, p, lattice_masks[l], item.bbox, &why)) {
          if (!outside)
            ++refused[describe(why)];
          continue;
        }
        if (outside)
          ++partials_outside;
        planned.push_back(item);
      }
    }
    t_boxes = now_wall() - t_boxes_start;
    const double t_plan_start = now_wall();
    {
      std::size_t left_out = outside_range;
      for (const auto &entry : refused)
        left_out += entry.second;
      mxi::print("Integrating %zu of them", planned.size() - partials_outside);
      if (partials_outside > 0)
        mxi::print(", and %zu partials centred outside the scan",
                   partials_outside);
      if (left_out > 0) {
        mxi::print("; not integrated:\n");
        if (outside_range > 0)
          mxi::print("  %8zu  outside the image range\n", outside_range);
        for (const auto &entry : refused)
          if (entry.first == describe(BoxRejection::kSmallZeta))
            mxi::print("  %8zu  %s, |zeta| below %g (--min-zeta)\n",
                       entry.second, entry.first.c_str(),
                       mask_options.min_zeta);
          else
            mxi::print("  %8zu  %s\n", entry.second, entry.first.c_str());
      } else {
        mxi::print("\n");
      }
    }
    if (planned.empty())
      return 1;

    // ONE PASS OR TWO (Graeme, 22 November). A single pass holds each closed
    // box until the scan block after its own is complete; on crowded data
    // that is most of its memory -- 900 images with c 200 A and sigma_m 0.17
    // degrees on 0.2 degree images: a footprint of 21.1 GB in one pass, 7.2 in
    // two, in the same 29 s on an M4 Max, too much for a small laptop. So
    // predicted here, from the boxes alone, before an image is read: walking
    // the images, each box open from its first to its last (pixels,
    // background and mask, 9 bytes a voxel), then held (5: the background
    // given back) until the block after its own -- 10 degrees, or
    // --scan-blocks -- is complete; the largest total. The footprint is taken
    // as twice that, as measured there (21.1 GB against 9.9 live: the
    // allocator cannot give back what the churn of boxes leaves scattered).
    // Over the budget -- --max-memory, else three-quarters of the machine's
    // memory (half until 24 November: 9uoa peaked at 32 GB where 46 was
    // predicted, 1.6 times its boxes, escoa_17938 2.1 times), or a
    // container's or job's limit -- two passes, and said; --one-pass insists.
    bool two_pass = args.has("--two-pass");
    double predicted_one_pass_gb = -1.0, predicted_two_pass_gb = -1.0;
    if (two_pass && args.has("--one-pass")) {
      mxi::eprint("mxi integrate: --one-pass or --two-pass, not both\n");
      return 2;
    }
    if (!args.has("--summation-only")) {
      std::int32_t z_lo = std::numeric_limits<std::int32_t>::max(), z_hi = 0,
                   deepest = 0;
      for (const Planned &q : planned) {
        z_lo = std::min(z_lo, q.bbox[4]);
        z_hi = std::max(z_hi, q.bbox[5]);
        deepest = std::max(deepest, q.bbox[5] - q.bbox[4]);
      }
      const double degrees =
          std::abs(e.scan.osc_width) * std::max(last_image - first_image, 1.0);
      const std::int32_t blocks =
          args.has("--scan-blocks")
              ? std::max(1, static_cast<std::int32_t>(
                                args.number("--scan-blocks", 1.0)))
              : std::max(
                    1, static_cast<std::int32_t>(std::lround(degrees / 10.0)));
      const std::int32_t span = std::max(z_hi - z_lo, 1);
      const std::int32_t block_len = (span + blocks - 1) / blocks;
      const std::int32_t chunk = static_cast<std::int32_t>(
          std::max(1.0, args.number("--window", 64.0)));
      const std::size_t n = static_cast<std::size_t>(span) + 2;
      std::vector<double> open_change(n, 0.0), held_change(n, 0.0);
      for (const Planned &q : planned) {
        const double voxels = static_cast<double>(q.bbox[1] - q.bbox[0]) *
                              static_cast<double>(q.bbox[3] - q.bbox[2]) *
                              static_cast<double>(q.bbox[5] - q.bbox[4]);
        const auto at = [&](std::int32_t z) {
          return static_cast<std::size_t>(std::clamp(z - z_lo, 0, span + 1));
        };
        // Open from the start of the chunk its first image is in to the end
        // of the chunk its last is in: boxes are opened and closed a chunk
        // at a time (--window, 64 images).
        const std::int32_t opened = z_lo + ((q.bbox[4] - z_lo) / chunk) * chunk;
        const std::int32_t closed =
            z_lo + ((q.bbox[5] - 1 - z_lo) / chunk + 1) * chunk;
        open_change[at(opened)] += 9.0 * voxels;
        open_change[at(closed)] -= 9.0 * voxels;
        const std::int32_t block =
            ((q.bbox[4] + q.bbox[5]) / 2 - z_lo) / std::max(block_len, 1);
        const std::int32_t release =
            block + 1 >= blocks ? z_hi
                                : z_lo + (block + 2) * block_len + deepest;
        if (release > closed) {
          held_change[at(closed)] += 5.0 * voxels;
          held_change[at(release)] -= 5.0 * voxels;
        }
      }
      double open = 0.0, held = 0.0, most_one = 0.0, most_two = 0.0;
      for (std::size_t z = 0; z < n; ++z) {
        open += open_change[z];
        held += held_change[z];
        most_one = std::max(most_one, open + held);
        most_two = std::max(most_two, open);
      }
      predicted_one_pass_gb = most_one / 1e9;
      predicted_two_pass_gb = most_two / 1e9;
      const bool told = args.has("--max-memory");
      const double budget_gb =
          told ? args.number("--max-memory", 0.0)
               : 0.75 * mxi::platform::physical_memory_mb() / 1024.0;
      const double footprint_gb = 2.0 * predicted_one_pass_gb;
      if (!two_pass && budget_gb > 0.0 && footprint_gb > budget_gb) {
        const std::string budget =
            told ? "--max-memory" : "three-quarters of this machine's memory";
        if (args.has("--one-pass")) {
          mxi::print("One pass, as asked (--one-pass), though it would hold "
                     "about %.3g GB of shoeboxes at once, some %.3g GB in all, "
                     "above %s (%.3g GB)\n",
                     predicted_one_pass_gb, footprint_gb, budget.c_str(),
                     budget_gb);
        } else {
          two_pass = true;
          mxi::print("Two passes over the images: one would hold about %.3g "
                     "GB of shoeboxes at once, some %.3g GB in all, above %s "
                     "(%.3g GB); two, about %.3g GB. --one-pass to insist\n",
                     predicted_one_pass_gb, footprint_gb, budget.c_str(),
                     budget_gb, predicted_two_pass_gb);
        }
      }
    }

    // In order of first image, so a block is a contiguous run of this vector --
    // sorted before the neighbours are found, which are indices into it: found
    // first, the sort shuffled them, and each box was masked with the
    // reflections of others.
    const double t_sort_start = now_wall();
    std::sort(planned.begin(), planned.end(),
              [](const Planned &a, const Planned &b) {
                return a.bbox[4] < b.bbox[4];
              });
    t_plan_sort = now_wall() - t_sort_start;

    // NEIGHBOURS, MASKED (docs/multi-lattice.md). Each reflection's box with
    // the voxels inside another reflection's foreground marked Overlapped:
    // left out of its background, kept in its foreground but flagged. As
    // DIALS's 3d_threaded integrator does; its default, 3d, finds the overlaps
    // and masks nothing with them. With two lattices on the images, a box's
    // background otherwise takes in the other lattice's spots. Which boxes
    // meet: a hash of 32 pixel tiles of the panel, then the three-dimensional
    // test.
    const bool mask_neighbours = !args.has("--no-mask-neighbours");
    // Reflections whose foregrounds overlap fitted together (fit_together),
    // by default (Graeme, 6 November, on the evidence in docs/integration.md):
    // found from the neighbours, in the one pass's fit. Where it cannot run,
    // each alone -- said only where it was asked for by name.
    const bool asked_overlaps = args.has("--fit-overlaps");
    bool fit_overlaps = !args.has("--no-fit-overlaps");
    if (fit_overlaps && !mask_neighbours) {
      if (asked_overlaps)
        mxi::print(
            "--fit-overlaps finds overlaps among the neighbours: not with "
            "--no-mask-neighbours\n");
      fit_overlaps = false;
    }
    if (fit_overlaps && (two_pass || args.has("--summation-only"))) {
      if (asked_overlaps)
        mxi::print("--fit-overlaps fits in the one pass's profile fitting: not "
                   "with --two-pass or --summation-only\n");
      fit_overlaps = false;
    }
    // The other lattices of this sweep (--mask-also, from integrate_several):
    // each with its own crystal and its own profile model, predicted and
    // boxed here for their foregrounds to be masked out of this lattice's
    // backgrounds -- not integrated, which their own runs do.
    struct Other {
      const Prediction *prediction;
      std::int32_t bbox[6];
      std::size_t lattice;
    };
    std::vector<Experiment> other_models;
    std::vector<MaskOptions> other_masks;
    std::vector<std::vector<Prediction>> other_predictions;
    std::vector<Other> others;
    if (mask_neighbours && args.has("--mask-also")) {
      const json::Value document =
          read_experiment_document(args.value("--mask-also", ""));
      const ExperimentList list = experiments_from_json(document);
      const json::Value &profiles = document["profile"];
      for (std::size_t k = 0; k < list.size(); ++k) {
        MaskOptions mk = mask_options;
        const json::Value &entry = document["experiment"].as_array()[k];
        if (entry["profile"].is_number() && profiles.is_array()) {
          const json::Value &pk = profiles.as_array()[static_cast<std::size_t>(
              entry["profile"].as_number())];
          mk.sigma_d = pk["sigma_b"].as_number();
          mk.sigma_m = pk["sigma_m"].as_number();
          if (pk["n_sigma"].is_number())
            mk.n_sigma = pk["n_sigma"].as_number();
        }
        other_models.push_back(list[k]);
        other_masks.push_back(mk);
        PredictOptions other_options = predict_options;
        other_options.padding = prediction_padding(mk, list[k].scan);
        other_predictions.push_back(predict(list[k], other_options));
      }
      for (std::size_t k = 0; k < other_models.size(); ++k)
        for (const Prediction &q : other_predictions[k]) {
          if (out_of_range(other_models[k], q))
            continue;
          if (d_max > 0.0 && other_models[k].crystal &&
              resolution(*other_models[k].crystal, q.h, q.k, q.l) > d_max)
            continue;
          Other o;
          o.prediction = &q;
          o.lattice = k;
          if (integration_bbox(other_models[k], q, other_masks[k], o.bbox))
            others.push_back(o);
        }
      mxi::print("Masking also %zu reflections of %zu other lattice%s\n",
                 others.size(), other_models.size(),
                 other_models.size() == 1 ? "" : "s");
    }
    // A reflection's box, its own lattice's or another's.
    const auto box_of = [&](std::size_t j) -> const std::int32_t * {
      return j < planned.size() ? planned[j].bbox
                                : others[j - planned.size()].bbox;
    };
    const auto panel_of = [&](std::size_t j) {
      return j < planned.size() ? planned[j].prediction->panel
                                : others[j - planned.size()].prediction->panel;
    };
    std::vector<std::vector<std::uint32_t>> neighbours(planned.size());
    // Each reflection's group of reflections whose foregrounds overlap, -1 if
    // none; each group's size.
    std::vector<std::int32_t> overlap_group(planned.size(), -1);
    std::vector<std::size_t> group_size;
    if (mask_neighbours) {
      // Tiles of 32 pixels and 16 images: keyed on the panel alone, a tile
      // held every reflection that ever fell there through the scan, and
      // over ten turns each box was tested against thousands -- 178 s for
      // 2.5 million boxes, all on one thread. In blocks of images too, each
      // meets only those near it in rotation; and the boxes are looked up
      // on every thread, each its own neighbours.
      constexpr std::int32_t kTile = 32, kTileZ = 16;
      const auto key = [](std::size_t panel_index, std::int32_t tx,
                          std::int32_t ty, std::int32_t tz) {
        // Packed; a collision only adds candidates, which the test refuses.
        return (static_cast<std::uint64_t>(panel_index & 0xff) << 56) |
               (static_cast<std::uint64_t>(static_cast<std::uint32_t>(tx) &
                                           0xffff)
                << 40) |
               (static_cast<std::uint64_t>(static_cast<std::uint32_t>(ty) &
                                           0xffff)
                << 24) |
               (static_cast<std::uint64_t>(static_cast<std::uint32_t>(tz)) &
                0xffffff);
      };
      const auto floor_div = [](std::int32_t a, std::int32_t b) {
        return a >= 0 ? a / b : -((-a + b - 1) / b);
      };
      const double t_tiles_start = now_wall();
      // The tiles in slabs of images, a table each, the slabs filled at
      // once: one table on one thread had been 0.41 s of 0.77 on an M4 Max
      // (Graeme, 14 November). A box crossing slabs is in each; the search
      // looks a tile up in its slab's table. Its neighbours sorted and made
      // unique after, the tables' order is nothing to the answer.
      const std::size_t boxes = planned.size() + others.size();
      std::int32_t tz_lo = std::numeric_limits<std::int32_t>::max();
      std::int32_t tz_hi = std::numeric_limits<std::int32_t>::min();
      for (std::size_t i = 0; i < boxes; ++i) {
        const std::int32_t *b = box_of(i);
        tz_lo = std::min(tz_lo, floor_div(b[4], kTileZ));
        tz_hi = std::max(tz_hi, floor_div(b[5] - 1, kTileZ));
      }
      const std::int32_t span = boxes ? tz_hi - tz_lo + 1 : 0;
      const std::int32_t slabs_wanted =
          static_cast<std::int32_t>(kParallelBlocks);
      const std::int32_t per =
          std::max<std::int32_t>(1, (span + slabs_wanted - 1) / slabs_wanted);
      const std::size_t slabs =
          span > 0 ? static_cast<std::size_t>((span + per - 1) / per) : 0;
      std::vector<std::unordered_map<std::uint64_t, std::vector<std::uint32_t>>>
          tiles(slabs);
      for_each_block(slabs, [&](std::size_t slab) {
        const std::int32_t lo = tz_lo + static_cast<std::int32_t>(slab) * per;
        const std::int32_t hi = lo + per - 1;
        auto &table = tiles[slab];
        for (std::size_t i = 0; i < boxes; ++i) {
          const std::int32_t *b = box_of(i);
          const std::int32_t z0 = std::max(floor_div(b[4], kTileZ), lo);
          const std::int32_t z1 = std::min(floor_div(b[5] - 1, kTileZ), hi);
          if (z0 > z1)
            continue;
          for (std::int32_t tx = floor_div(b[0], kTile);
               tx <= floor_div(b[1] - 1, kTile); ++tx)
            for (std::int32_t ty = floor_div(b[2], kTile);
                 ty <= floor_div(b[3] - 1, kTile); ++ty)
              for (std::int32_t tz = z0; tz <= z1; ++tz)
                table[key(panel_of(i), tx, ty, tz)].push_back(
                    static_cast<std::uint32_t>(i));
        }
      });
      const auto slab_of = [&](std::int32_t tz) {
        return static_cast<std::size_t>((tz - tz_lo) / per);
      };
      const auto look_up = [&](std::size_t from, std::size_t to) {
        for (std::size_t i = from; i < to; ++i) {
          const std::int32_t *b = planned[i].bbox;
          std::vector<std::uint32_t> &mine = neighbours[i];
          for (std::int32_t tx = floor_div(b[0], kTile);
               tx <= floor_div(b[1] - 1, kTile); ++tx)
            for (std::int32_t ty = floor_div(b[2], kTile);
                 ty <= floor_div(b[3] - 1, kTile); ++ty)
              for (std::int32_t tz = floor_div(b[4], kTileZ);
                   tz <= floor_div(b[5] - 1, kTileZ); ++tz) {
                const auto &table = tiles[slab_of(tz)];
                const auto it =
                    table.find(key(planned[i].prediction->panel, tx, ty, tz));
                if (it == table.end())
                  continue;
                for (std::uint32_t j : it->second) {
                  if (j == i)
                    continue;
                  const std::int32_t *c = box_of(j);
                  if (c[0] < b[1] && b[0] < c[1] && c[2] < b[3] &&
                      b[2] < c[3] && c[4] < b[5] && b[4] < c[5])
                    mine.push_back(j);
                }
              }
          std::sort(mine.begin(), mine.end());
          mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
        }
      };
      {
        const std::size_t n = planned.size();
        const std::size_t parts =
            std::max<std::size_t>(1, std::min(workers, n));
        std::vector<std::thread> pool;
        const double t_look_start = now_wall();
        t_plan_tiles = t_look_start - t_tiles_start;
        for (std::size_t k = 0; k < parts; ++k)
          pool.emplace_back(look_up, n * k / parts, n * (k + 1) / parts);
        for (std::thread &t : pool)
          t.join();
        t_plan_look = now_wall() - t_look_start;
      }
      std::size_t meeting = 0;
      for (const auto &n : neighbours)
        meeting += n.empty() ? 0 : 1;
      detail("Neighbours masked: %zu of the boxes meet another\n", meeting);
      if (fit_overlaps) {
        // Of the boxes that meet, the pairs whose foregrounds share a voxel,
        // each under its own lattice's models -- this run's reflections only:
        // another run's (--mask-also) are masked, not fitted -- joined into
        // groups through every pair, as a union-find.
        std::vector<std::vector<std::uint32_t>> meets(planned.size());
        const auto meet_range = [&](std::size_t from, std::size_t to) {
          for (std::size_t i = from; i < to; ++i) {
            const std::uint32_t li = planned[i].lattice;
            for (std::uint32_t j : neighbours[i]) {
              if (j <= i || j >= planned.size())
                continue;
              const std::uint32_t lj = planned[j].lattice;
              if (foregrounds_meet(experiments[li], *planned[i].prediction,
                                   lattice_masks[li], planned[i].bbox,
                                   experiments[lj], *planned[j].prediction,
                                   lattice_masks[lj], planned[j].bbox))
                meets[i].push_back(j);
            }
          }
        };
        {
          const std::size_t n = planned.size();
          const std::size_t parts =
              std::max<std::size_t>(1, std::min(workers, n));
          std::vector<std::thread> pool;
          const double t_meet_start = now_wall();
          for (std::size_t k = 0; k < parts; ++k)
            pool.emplace_back(meet_range, n * k / parts, n * (k + 1) / parts);
          for (std::thread &t : pool)
            t.join();
          t_plan_meet = now_wall() - t_meet_start;
        }
        const double t_groups_start = now_wall();
        std::vector<std::uint32_t> parent(planned.size());
        for (std::size_t i = 0; i < planned.size(); ++i)
          parent[i] = static_cast<std::uint32_t>(i);
        const auto root = [&](std::uint32_t x) {
          while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
          }
          return x;
        };
        for (std::size_t i = 0; i < planned.size(); ++i)
          for (std::uint32_t j : meets[i])
            parent[root(static_cast<std::uint32_t>(i))] = root(j);
        std::vector<std::size_t> members(planned.size(), 0);
        for (std::size_t i = 0; i < planned.size(); ++i)
          ++members[root(static_cast<std::uint32_t>(i))];
        std::unordered_map<std::uint32_t, std::int32_t> id_of;
        for (std::size_t i = 0; i < planned.size(); ++i) {
          const std::uint32_t r = root(static_cast<std::uint32_t>(i));
          if (members[r] < 2)
            continue;
          auto [it, fresh] =
              id_of.emplace(r, static_cast<std::int32_t>(group_size.size()));
          if (fresh)
            group_size.push_back(members[r]);
          overlap_group[i] = it->second;
        }
        std::size_t in_groups = 0;
        for (std::size_t n : group_size)
          in_groups += n;
        mxi::print(
            "Overlapping foregrounds: %zu reflections in %zu groups, to be "
            "fitted together\n",
            in_groups, group_size.size());
        t_plan_groups = now_wall() - t_groups_start;
      }
    }

    // ONE PASS OVER THE FRAMES, WITH SHOEBOXES OPEN ACROSS THEM
    //
    // Blocks of images do not work here. A reflection near the rotation axis
    // spans n_sigma sigma_m / |zeta| in phi, which at the zeta cut is about a
    // hundred and fifty frames, and one of those in a block forces the whole
    // block to read that far -- and the next block to read it again. On three
    // hundred frames with blocks of ten that was 2951 reads of 300 frames.
    //
    // So the frames are walked once in order instead. A shoebox opens when the
    // frame it starts on comes round, takes a slice from every frame it spans,
    // and is integrated and released on the frame it ends. Every frame is read
    // exactly once and memory is bounded by what is open at the time, which is
    // what the block size was trying to bound anyway.
    Table out;
    out.nrows = planned.size();
    Column &miller =
        out.int_column("miller_index", "cctbx::miller::index<>", 3);
    Column &panel_column = out.int_column("panel", "std::size_t", 1);
    Column &id = out.int_column("id", "int", 1);
    Column &imageset = out.int_column("imageset_id", "int", 1);
    Column &flags = out.int_column("flags", "std::size_t", 1);
    Column &entering = out.int_column("entering", "bool", 1);
    Column &bbox = out.int_column("bbox", "int6", 6);
    Column &n_fg = out.int_column("num_pixels.foreground", "int", 1);
    Column &n_bg = out.int_column("num_pixels.background", "int", 1);
    Column &n_val = out.int_column("num_pixels.valid", "int", 1);
    Column &cal_px = out.real_column("xyzcal.px", "vec3<double>", 3);
    Column &cal_mm = out.real_column("xyzcal.mm", "vec3<double>", 3);
    Column &s1_column = out.real_column("s1", "vec3<double>", 3);
    Column &isum = out.real_column("intensity.sum.value", "double", 1);
    Column &ivar = out.real_column("intensity.sum.variance", "double", 1);
    // Each variance with no signal, for scaling to add the model's signal to
    // (docs/integration.md, "The fitted variance").
    Column &ivar_bg =
        out.real_column("intensity.sum.variance_background", "double", 1);
    Column &bmean = out.real_column("background.mean", "double", 1);
    Column &bsum = out.real_column("background.sum.value", "double", 1);
    Column &bsumvar = out.real_column("background.sum.variance", "double", 1);
    Column &qe_column = out.real_column("qe", "double", 1);
    Column &lp_column = out.real_column("lp", "double", 1);
    Column &obs_px = out.real_column("xyzobs.px.value", "vec3<double>", 3);
    Column &obs_px_var =
        out.real_column("xyzobs.px.variance", "vec3<double>", 3);
    Column &obs_mm = out.real_column("xyzobs.mm.value", "vec3<double>", 3);
    Column &d_column = out.real_column("d", "double", 1);
    // Where the reflection WAS against where it was predicted, in the frame
    // the images are in: pixels on the detector and images along the scan.
    // Both ends are in the same frame -- the prediction is the pixel that
    // fires, parallax included, and the centroid is of the counts that pixel
    // recorded -- so this is a straight difference and needs no correction.
    //
    // Not a DIALS column. For post-analysis of how well positions were
    // predicted, which is otherwise a join and a subtraction every time.
    Column &res_px = out.real_column("xyzres.px.value", "vec3<double>", 3);
    Column &res_px_var =
        out.real_column("xyzres.px.variance", "vec3<double>", 3);
    Column &iprf = out.real_column("intensity.prf.value", "double", 1);
    Column &iprf_var = out.real_column("intensity.prf.variance", "double", 1);
    Column &iprf_var_bg =
        out.real_column("intensity.prf.variance_background", "double", 1);
    Column &prf_cc = out.real_column("profile.correlation", "double", 1);
    // How much of each reflection the detector actually recorded. Not a DIALS
    // column; written because 11 per cent of reflections here touch a module
    // gap and 5 per cent lose half their box to one, and nothing else in the
    // table says so.
    Column &measured = out.real_column("profile.measured", "double", 1);
    Column &zeta_column = out.real_column("zeta", "double", 1);
    Column &part_column = out.real_column("partiality", "double", 1);
    Column &partial_id = out.int_column("partial_id", "std::size_t", 1);
    Column &n_bg_used = out.int_column("num_pixels.background_used", "int", 1);
    // The background's dispersion, under --save-background-parameters only:
    // measured while it is under investigation (docs/backstop.md), so that by
    // default the table is what it was.
    const bool save_background = args.has("--save-background-parameters");
    Column *bg_dispersion =
        save_background ? &out.real_column("background.dispersion", "double", 1)
                        : nullptr;
    Column *bg_dispersion_trimmed =
        save_background
            ? &out.real_column("background.dispersion_trimmed", "double", 1)
            : nullptr;
    Column *n_bg_trimmed =
        save_background
            ? &out.int_column("num_pixels.background_trimmed", "int", 1)
            : nullptr;
    Column &obs_mm_var =
        out.real_column("xyzobs.mm.variance", "vec3<double>", 3);

    const bool save = args.has("--save-shoeboxes");
    std::string shoebox_bytes;
    // Saved shoeboxes come out in the order they close, which is not the order
    // of the table, so they are held by row and encoded at the end.
    std::vector<Shoebox> saved;
    if (save)
      saved.resize(planned.size());

    std::unique_ptr<mxi::series::Reader> reader = images->reader();
    // The keys, in the order the series gives them. Reading each one to build
    // a frame-number-to-key map first would read every chunk twice, which on
    // the thirty degree sweep was most of the run: 18 of 21 seconds spent
    // fetching compressed bytes that were then fetched again.
    //
    // The loop below is driven by the frames as they arrive instead, and
    // checks they arrive in order rather than assuming it -- the Series
    // interface promises keys that can be read, not keys in sequence.
    const std::vector<std::string> keys = images->ready();

    mxi::series::Frame frame;
    std::vector<std::uint8_t> pixels;
    std::size_t frames_read = 0;
    // Which frames any shoebox wanted, so "frames read" can be compared with
    // something rather than left to be compared with the image count.
    std::set<std::int32_t> wanted;
    std::size_t bad_pixels = 0, overloaded_pixels = 0;
    std::size_t most_open = 0;
    const Vec3 s0 = e.beam.s0();
    const Vec3 axis = e.goniometer.lab_axis();

    // The shoeboxes currently open, by their row in the table.

    // Each box's account for --timing: the background fit's time and
    // iterations, integrate_shoebox's time, the whole close's.
    std::vector<float> fit_time(planned.size(), 0.0f),
        shoebox_time(planned.size(), 0.0f), close_time(planned.size(), 0.0f);
    std::vector<std::uint8_t> fit_iterations(planned.size(), 0);
    const auto close = [&](std::size_t row, Shoebox *box) -> bool {
      const double close_start = now_wall();
      const Prediction &p = *planned[row].prediction;
      const IntegratedReflection r = integrate_shoebox(box, integrate_options);
      fit_time[row] = static_cast<float>(r.background_seconds);
      fit_iterations[row] =
          static_cast<std::uint8_t>(std::min(r.background_iterations, 255));
      shoebox_time[row] = static_cast<float>(now_wall() - close_start);
      struct Account {
        std::vector<float> &into;
        std::size_t row;
        double start;
        ~Account() { into[row] = static_cast<float>(now_wall() - start); }
      } account{close_time, row, close_start};
      miller.ints[row * 3 + 0] = p.h;
      miller.ints[row * 3 + 1] = p.k;
      miller.ints[row * 3 + 2] = p.l;
      panel_column.ints[row] = static_cast<std::int64_t>(p.panel);
      const std::uint32_t lattice = planned[row].lattice;
      id.ints[row] = whole_id(lattice);
      imageset.ints[row] = 0;
      // DIALS' convention for a reflection that reaches a masked pixel, read
      // from its source and confirmed on a real integration. A foreground
      // with pixels missing makes the summed intensity not this reflection's
      // intensity -- summation cannot put back what the gap took -- so it is
      // not flagged as integrated by summation, and it says why. The profile
      // fitted intensity, which does put it back, keeps its own flag.
      //
      // Setting kIntegratedSum on these regardless let 1415 gap-crossing
      // reflections into dials.scale where DIALS lets 62, and the combined
      // intensity leans on the sum for strong reflections -- so a truncated
      // sum flagged as good is what scaling rejected, clustered along every
      // module edge.
      flags.ints[row] = flag::kPredicted | summation_flags(r);
      entering.ints[row] = p.s1.dot(axis.cross(s0)) > 0.0 ? 1 : 0;
      for (std::int32_t k = 0; k < 6; ++k)
        bbox.ints[row * 6 + k] = box->bbox[k];
      n_fg.ints[row] = static_cast<std::int64_t>(r.n_foreground);
      n_bg.ints[row] = static_cast<std::int64_t>(r.n_background);
      n_val.ints[row] = static_cast<std::int64_t>(r.n_valid);
      cal_px.reals[row * 3 + 0] = p.px_fast;
      cal_px.reals[row * 3 + 1] = p.px_slow;
      cal_px.reals[row * 3 + 2] = p.z;
      const auto mm = panel.px_to_mm(p.px_fast, p.px_slow);
      cal_mm.reals[row * 3 + 0] = mm.first;
      cal_mm.reals[row * 3 + 1] = mm.second;
      cal_mm.reals[row * 3 + 2] = p.phi;
      for (std::int32_t k = 0; k < 3; ++k)
        s1_column.reals[row * 3 + k] = p.s1[k];
      isum.reals[row] = r.intensity;
      ivar.reals[row] = r.variance;
      ivar_bg.reals[row] = r.variance_background;
      bmean.reals[row] = r.background_mean;
      bsum.reals[row] = r.background_sum;
      bsumvar.reals[row] = r.background_sum_variance;
      qe_column.reals[row] = quantum_efficiency(panel, p.s1);
      lp_column.reals[row] = lorentz_polarization(e.beam, e.goniometer, p.s1);
      const Experiment &le = experiments[lattice];
      d_column.reals[row] =
          le.crystal ? resolution(*le.crystal, p.h, p.k, p.l) : 0.0;
      const double z_of = compute_zeta(e, p.s1);
      zeta_column.reals[row] = z_of;
      part_column.reals[row] =
          partiality(e.scan, p.phi, z_of, lattice_masks[lattice].sigma_m,
                     box->bbox[4], box->bbox[5]);
      // Every reflection here is its own, since nothing splits one across two
      // rows; DIALS uses this to tie the pieces of a split reflection together.
      partial_id.ints[row] = static_cast<std::int64_t>(row);
      // Everything not foreground was used: this integrator has no second
      // round of rejection on top of the GLM's own weighting.
      n_bg_used.ints[row] = static_cast<std::int64_t>(r.n_background);
      if (save_background) {
        bg_dispersion->reals[row] = r.background_dispersion;
        bg_dispersion_trimmed->reals[row] = r.background_dispersion_trimmed;
        n_bg_trimmed->ints[row] =
            static_cast<std::int64_t>(r.n_background_trimmed);
      }
      // The centroid variance in millimetres and radians. The px values it
      // comes from do not reproduce DIALS' and neither will these.
      obs_mm_var.reals[row * 3 + 0] =
          r.centroid_variance_fast * panel.pixel_size[0] * panel.pixel_size[0];
      obs_mm_var.reals[row * 3 + 1] =
          r.centroid_variance_slow * panel.pixel_size[1] * panel.pixel_size[1];
      obs_mm_var.reals[row * 3 + 2] = r.centroid_variance_z *
                                      Scan::radians(e.scan.osc_width) *
                                      Scan::radians(e.scan.osc_width);
      const double of = r.centroid_valid ? r.centroid_fast : p.px_fast;
      const double os = r.centroid_valid ? r.centroid_slow : p.px_slow;
      const double oz = r.centroid_valid ? r.centroid_z : p.z;
      obs_px.reals[row * 3 + 0] = of;
      obs_px.reals[row * 3 + 1] = os;
      obs_px.reals[row * 3 + 2] = oz;
      obs_px_var.reals[row * 3 + 0] = r.centroid_variance_fast;
      obs_px_var.reals[row * 3 + 1] = r.centroid_variance_slow;
      obs_px_var.reals[row * 3 + 2] = r.centroid_variance_z;
      // The residual, NaN where there was no signal to find a centre in. The
      // observed column falls back to the prediction there because dials.scale
      // stops on a NaN in it; this column is ours, so it can say "nothing
      // measured" honestly instead of claiming a residual of exactly zero.
      //
      // The variance is the centroid's only. The prediction has an
      // uncertainty too, from the refined model's covariance, and it is not
      // propagated here -- so a pull of residual over sigma larger than one
      // is prediction error PLUS whatever that leaves out.
      {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        // From the UNCLIPPED centre of mass, whose uncertainty was checked;
        // not from xyzobs.px.value, whose is overconfident. So this is not
        // xyzobs - xyzcal, and is not meant to be.
        const bool has = r.unbiased_valid;
        res_px.reals[row * 3 + 0] = has ? r.unbiased_fast - p.px_fast : nan;
        res_px.reals[row * 3 + 1] = has ? r.unbiased_slow - p.px_slow : nan;
        res_px.reals[row * 3 + 2] = has ? r.unbiased_z - p.z : nan;
        res_px_var.reals[row * 3 + 0] = has ? r.unbiased_variance_fast : nan;
        res_px_var.reals[row * 3 + 1] = has ? r.unbiased_variance_slow : nan;
        res_px_var.reals[row * 3 + 2] = has ? r.unbiased_variance_z : nan;
      }
      const auto obs_mm_pair = panel.px_to_mm(of, os);
      obs_mm.reals[row * 3 + 0] = obs_mm_pair.first;
      obs_mm.reals[row * 3 + 1] = obs_mm_pair.second;
      obs_mm.reals[row * 3 + 2] = e.scan.phi_from_z(oz);
      return r.valid;
    };

    // WINDOWS, AND WHY NOT A PIPELINE
    //
    // Threading only the reads settles at about one core in use. The thread
    // that owns the shoeboxes has 111 of the 310 seconds of work on it --
    // building masks, filling, background and summation -- so the readers
    // finish their lookahead and wait. No amount of reader threads fixes that.
    //
    // The in-order constraint that forced the pipeline is not actually
    // needed. A frame writes only its own z plane of a shoebox, so two frames
    // of the same box can be filled by two threads at once without touching
    // the same double. What needs ordering is nothing; what needs a box to
    // exist is everything.
    //
    // The scan is read in chunks of frames, and a box stays open from the
    // chunk its first frame is in to the chunk its last frame is in -- so a
    // frame is read once a pass however deep the boxes crossing it are.
    // Within a chunk the boxes are built, the frames fetched, decompressed
    // and filled, and the finished boxes integrated, each in parallel.
    //
    // The chunk is short because the boxes now outlive it: what is open at
    // once is the chunk's worth of boxes plus those still running on from
    // before, and a thousand frames of those is tens of gigabytes. Sixty-four
    // frames keeps sixteen threads decompressing four frames each.
    const std::size_t window =
        static_cast<std::size_t>(std::max(1.0, args.number("--window", 64.0)));
    // A cap on the boxes opened in one chunk, which shortens the chunk rather
    // than dropping boxes when it bites.
    // Boxes opened a chunk, by default 6000 a thread and never fewer than
    // 20000. A chunk ends where opening stops, so on dense data a fixed 20000
    // cut ferritin's 64 frame chunks to some 11 frames, and 11 of 32 threads
    // had a frame to read: a third of them busy. The cap bounds memory, so it
    // grows with the threads that need the frames, not without limit.
    const std::size_t default_boxes =
        std::max<std::size_t>(20000, 6000 * workers);
    const std::size_t max_boxes = static_cast<std::size_t>(std::max(
        1.0, args.number("--max-boxes", static_cast<double>(default_boxes))));

    // Run body(i, worker) for i in [0, count), a unit at a time as each thread
    // comes free, where worker is this call's number for the thread running
    // it: 0 for the calling thread, 1 to workers - 1 for the pool's. Anything
    // kept per thread must be indexed by it and not by thread_local state,
    // which outlives the call, the images and the models: the calling thread
    // takes part in every call, and the pool's threads (parallel.cc) live as
    // long as the program. Thread_local lane numbers were a data race once
    // (docs/integration_history.md).
    //
    // The pool's threads, not new ones: a chunk makes a dozen calls and more,
    // one a batch of 4096 boxes in profile fitting, and each had made and
    // joined every thread it used -- 35 of them on 36 cores (29 December). An
    // exception in one comes back to the calling thread, as it did.
    const auto in_parallel_by_worker = [&](std::size_t count, auto &&body) {
      for_each_index_by_worker(
          count, [&](std::size_t i, std::size_t worker) { body(i, worker); });
    };
    const auto in_parallel = [&](std::size_t count, auto &&body) {
      in_parallel_by_worker(count,
                            [&](std::size_t i, std::size_t) { body(i); });
    };

    // ONE PASS OVER THE IMAGES, AND WHY IT GIVES THE TWO PASSES' ANSWER
    //
    // The reference profiles are learned from the reflections themselves, so
    // none exists until something has been integrated, and the images used to
    // be read twice: once to sum and to learn, once to fit. But a reflection's
    // profile comes only from the cells near it, and a cell is complete once
    // the scan has passed every box that learns into its block. So one pass
    // holds each shoebox until the blocks its profile is interpolated from are
    // final, fits it and lets it go. That is NOT a profile learned from part of
    // a scan and applied to the rest: every fit uses the finished profile it
    // would have used anyway, the profiles are learned in the same order, and
    // a held box is the box the second pass would rebuild -- so the table is
    // the same bytes, which python/tests/test_single_pass.py holds. --two-pass
    // keeps the old way, to compare against.
    // A profile grid a lattice, each on its own profile model's scale; the
    // first's what the rest reads where there is one lattice.
    std::vector<GridSpec> grids(n_lattices);
    for (std::size_t l = 0; l < n_lattices; ++l) {
      // Six, not the library's four: a reflection cut by a gap came out high,
      // the reference broader than its spot, and a third of that was the
      // grid's smoothing -- gone at six for nothing in time, merging as well
      // (docs/outstanding.md, item 2).
      grids[l].n = static_cast<std::int32_t>(args.number("--grid-points", 6.0));
      grids[l].sigma_d = lattice_masks[l].sigma_d;
      grids[l].sigma_m = lattice_masks[l].sigma_m;
      grids[l].half_width = lattice_masks[l].n_sigma;
      grids[l].subdivisions =
          static_cast<std::int32_t>(args.number("--subdivisions", 5.0));
    }
    // One scan block per 10 degrees of the range integrated, unless told: the
    // profile drifts along the scan, so a block should be a fixed ANGLE rather
    // than a fixed fraction of the scan -- and a reflection is fitted only once
    // the block after its own is complete, so the block's length is how long
    // its shoebox must wait in a single pass. Five blocks whatever the scan,
    // the old default, made 72 degree blocks of a 360 degree scan.
    const double range_degrees =
        std::abs(e.scan.osc_width) * std::max(last_image - first_image, 1.0);
    const std::int32_t scan_blocks =
        args.has("--scan-blocks")
            ? std::max(1, static_cast<std::int32_t>(
                              args.number("--scan-blocks", 1.0)))
            : std::max(1, static_cast<std::int32_t>(
                              std::lround(range_degrees / 10.0)));
    // Reference profiles a lattice, each learned from its own reflections
    // alone and laid out alike -- the same regions, the same scan blocks -- so
    // that what depends on a reflection's place alone is the same for every
    // lattice: the first's stands for all of them there.
    std::vector<ReferenceProfiles> references;
    for (std::size_t l = 0; l < n_lattices; ++l)
      references.push_back(make_reference(
          grids[l], static_cast<std::int32_t>(args.number("--regions", 3.0)),
          scan_blocks, e.detector.size(), first_image, last_image));
    ReferenceProfiles &reference = references[0];
    const bool fitting = !args.has("--summation-only");
    // ONE PASS over the images unless --two-pass: a reflection is fitted as
    // soon as the scan blocks its profile is interpolated from are complete,
    // its shoebox held until then. See "One pass over the images" in
    // docs/integration.md; the answer is the two passes' own, byte for byte.
    const bool single_pass = fitting && !two_pass;
    // Which reflections are worth learning from: strong, nearly whole, and
    // mostly inside the grid. DIALS marks these `reference_spot`.
    const double least_signal = args.number("--reference-signal", 10.0);
    // How much of a reflection must have been measured for its fit to count.
    const double least_measured = args.number("--least-measured", 0.6);

    // For one pass: the scan block each reflection learns into, the last block
    // its fit waits for -- the neighbours the interpolation uses, exactly --
    // and the frame after which every box learning into a block has closed.
    // All known before a frame is read: they depend on positions alone.
    const std::int32_t n_blocks = std::max(reference.blocks, 1);
    std::vector<std::int32_t> block_done(
        static_cast<std::size_t>(n_blocks),
        std::numeric_limits<std::int32_t>::min());
    std::vector<std::int32_t> learns_into, waits_for;
    if (single_pass) {
      learns_into.assign(planned.size(), 0);
      waits_for.assign(planned.size(), 0);
      in_parallel(planned.size(), [&](std::size_t r) {
        const Prediction &q = *planned[r].prediction;
        learns_into[r] = block_of_cell(
            reference,
            reference.region_of(panel, static_cast<std::size_t>(q.panel),
                                q.px_fast, q.px_slow, q.z));
        std::int32_t last = 0;
        for (const Neighbour &nb :
             neighbours_of(reference, panel, static_cast<std::size_t>(q.panel),
                           q.px_fast, q.px_slow, q.z))
          if (nb.weight > 0.0)
            last = std::max(last, block_of_cell(reference, nb.region));
        waits_for[r] = last;
      });
      for (std::size_t r = 0; r < planned.size(); ++r) {
        std::int32_t &done =
            block_done[static_cast<std::size_t>(learns_into[r])];
        done = std::max(done, planned[r].bbox[5]);
      }
    }
    // Blocks final in order, as their boxes all close: each against its own
    // average if it has spots, else the latest earlier one's, else -- no
    // earlier block having any -- it waits for the first later one that
    // does. finalise_reference's rule, a block at a time.
    // A lattice at a time: one lattice's empty block borrows its own latest
    // average, never another lattice's, whose grid is on another scale.
    std::int32_t finalised_through = -1;
    std::vector<std::vector<std::int32_t>> waiting_empty(n_lattices);
    std::vector<std::vector<double>> latest_average(n_lattices);
    std::vector<char> have_average(n_lattices, 0);
    const auto finalise_closed = [&](std::int32_t closed_to) {
      while (finalised_through + 1 < n_blocks &&
             block_done[static_cast<std::size_t>(finalised_through + 1)] <=
                 closed_to) {
        const std::int32_t b = ++finalised_through;
        for (std::size_t l = 0; l < n_lattices; ++l) {
          ReferenceProfiles &own = references[l];
          std::vector<double> average;
          if (block_average(own, b, &average)) {
            for (std::int32_t w : waiting_empty[l])
              finalise_block(&own, w, 10, average);
            waiting_empty[l].clear();
            finalise_block(&own, b, 10, average);
            latest_average[l] = average;
            have_average[l] = 1;
          } else if (have_average[l]) {
            finalise_block(&own, b, 10, latest_average[l]);
          } else {
            waiting_empty[l].push_back(b);
          }
        }
      }
    };
    // Every block up to this one is final.
    // Every lattice's: no lattice still waiting on any of them.
    const auto final_through = [&]() {
      std::int32_t through = finalised_through;
      for (const std::vector<std::int32_t> &waiting : waiting_empty)
        if (!waiting.empty())
          through = std::min(through, waiting.front() - 1);
      return through;
    };
    std::vector<Shoebox> held;
    std::vector<std::size_t> held_rows;
    // A held box's cells, if it was learned from: fitting uses them rather
    // than computing them again.
    std::vector<PixelCells> held_cells;
    // The arrays of boxes done with, for the boxes to come (box_pool.hh); not
    // with --save-shoeboxes, where every box is kept to the end.
    BoxPool pool;
    std::vector<Voxels> fit_background(std::max<std::size_t>(workers, 1));
    std::size_t most_held = 0;
    // A box's memory as allocated: its pixels, mask and background. The held
    // figure had counted the first two only (22 November).
    const auto box_memory = [](const Shoebox &b) {
      return static_cast<double>(b.data.capacity() * sizeof(float) +
                                 b.mask.capacity() +
                                 b.background.capacity() * sizeof(float));
    };
    double most_held_bytes = 0.0;

    // One reflection's profile fit, which both ways of reading the images
    // call: against its own pixels, with the reference profile interpolated
    // between the neighbouring cells and carried onto them.
    // The fit's time, summed across threads, by stage: interpolating the
    // reference, carrying it onto the pixels, and the least squares.
    ThreadSeconds t_fit_interpolate, t_fit_onto, t_fit_solve;
    // A fit recorded in the table, the CPU's or the device's alike.
    // Why a reflection was not profile fitted, counted, the CPU's way and the
    // device's: scaling takes only profile-fitted observations, so every one
    // lost here is lost to the merged data, and a third of a data set's
    // failing said nothing of which reason it was.
    std::atomic<std::size_t> prf_no_box{0}, prf_no_reference{0},
        prf_no_pixels{0}, prf_off_foreground{0}, prf_masked{0},
        prf_degenerate{0}, prf_device{0}, prf_too_little{0};
    // Each reflection's reason, written as profile.failure: 0 fitted, else why
    // not (FitFailure), so that where a data set's fits fail can be looked at.
    std::vector<std::uint8_t> failure_of(planned.size(), 0);
    // The counter of each reason a fit failed: failed counts one, and a fit
    // done after all (--fit-overlaps) uncounts it.
    const auto counter_for = [&](FitFailure why) -> std::atomic<std::size_t> * {
      std::atomic<std::size_t> *counter = &prf_degenerate;
      switch (why) {
      case FitFailure::no_box:
        counter = &prf_no_box;
        break;
      case FitFailure::no_reference:
        counter = &prf_no_reference;
        break;
      case FitFailure::no_pixels:
        counter = &prf_no_pixels;
        break;
      case FitFailure::profile_off_foreground:
        counter = &prf_off_foreground;
        break;
      case FitFailure::foreground_masked:
        counter = &prf_masked;
        break;
      case FitFailure::too_little:
        counter = &prf_too_little;
        break;
      case FitFailure::device:
        counter = &prf_device;
        break;
      default:
        break;
      }
      return counter;
    };
    const auto failed = [&](std::size_t row, FitFailure why) {
      failure_of[row] = static_cast<std::uint8_t>(why);
      std::atomic<std::size_t> *counter = counter_for(why);
      counter->fetch_add(1, std::memory_order_relaxed);
    };
    const auto record_fit = [&](std::size_t row, const ProfileFit &fit) {
      if (!fit.valid) {
        failed(row,
               fit.why == FitFailure::none ? FitFailure::degenerate : fit.why);
        return;
      }
      // A fit is an extrapolation when part of the reflection is missing,
      // and past some point it is guesswork dressed as a measurement. The
      // intensity is still written, so it can be looked at; the flag that
      // says it was profile fitted is not, so nothing downstream merges it
      // by accident.
      measured.reals[row] = fit.measured;
      if (fit.measured < least_measured) {
        failed(row, FitFailure::too_little);
        return;
      }
      iprf.reals[row] = fit.intensity;
      iprf_var.reals[row] = fit.variance;
      iprf_var_bg.reals[row] = fit.variance_background;
      prf_cc.reals[row] = fit.correlation;
      flags.ints[row] |= flag::kIntegratedPrf;
    };

    const auto fit_one = [&](std::size_t row, Shoebox &box,
                             const PixelCells *cells) {
      if (box.data.empty()) {
        failed(row, FitFailure::no_box);
        return;
      }
      if (!integrate_options.fill_background) // as integrate_shoebox fitted it
        box.background.assign(box.size(), static_cast<float>(bmean.reals[row]));
      const Prediction &q = *planned[row].prediction;
      // The background the GLM found in the first pass, put back so the
      // fit subtracts the same thing the sum did.
      box.background.assign(box.size(), static_cast<float>(bmean.reals[row]));
      // No transform here. The second pass fits against the pixels, so
      // carrying the counts onto the grid is work whose answer is thrown
      // away -- and it is the same cost as carrying the profile back, so
      // doing both doubled this phase.
      //
      // A weighted average of the nearby profiles, not the nearest one:
      // taking the nearest makes the model jump at a cell boundary, so two
      // reflections either side of one are fitted with different profiles.
      // Its own lattice's reference profiles, on its own lattice's grid.
      const std::uint32_t lattice = planned[row].lattice;
      const double f0 = Timing::now();
      const std::vector<double> local = profile_at(
          references[lattice], panel, static_cast<std::size_t>(q.panel),
          q.px_fast, q.px_slow, q.z);
      const double f1 = Timing::now();
      t_fit_interpolate.add(f1 - f0);
      if (local.size() != grids[lattice].size()) {
        failed(row, FitFailure::no_reference);
        return;
      }
      // Fitted against the PIXELS, with the profile carried onto them,
      // rather than against the grid with the pixels carried onto it. The
      // two give the same intensity and very different variances: the grid
      // has more points than the shoebox has pixels and one pixel's counts
      // reach several of them, so treating its points as independent
      // overcounts the information. Measured against DIALS, the grid fit
      // claimed a variance 0.35 of the summed one at high resolution where
      // DIALS has 0.84 -- errors too small by 1.6, and everything weighted
      // by them wrong.
      const std::vector<double> on_pixels =
          profile_on_pixels(e, box, q.s1, q.phi, grids[lattice], local, cells);
      const double f2 = Timing::now();
      t_fit_onto.add(f2 - f1);
      if (on_pixels.empty()) {
        failed(row, FitFailure::no_pixels);
        return;
      }
      const ProfileFit fit =
          fit_on_pixels(box, on_pixels, integrate_options.gain);
      t_fit_solve.add(Timing::now() - f2);
      record_fit(row, fit);
    };

    std::vector<Shoebox> boxes;
    std::size_t at = 0;
    std::int32_t pass = 0;
    std::size_t references_used = 0;
    double t_transform = 0.0, t_fit = 0.0;
    // Boxes OUTLIVE a chunk of frames. Each chunk opens the boxes that start
    // in it, reads its frames once into every open box, and closes the boxes
    // whose last frame it held.
    //
    // It used to be windows of boxes that read every frame they touched and
    // then discarded the boxes. A box starting in one window and ending past
    // it made that window read on into the next one's frames, and the next
    // window read them again for its own -- and near-axis reflections run forty
    // to eighty frames deep, so every boundary repeated them. On a 3600 frame
    // Eiger 16M run that was 20224 frames read for 3600 wanted, 5.62 reads a
    // frame over two passes where 2.0 is the floor. Decompression was the
    // same 10 to 12 ms a frame as the spot finder; there were five times as
    // many of them.
    // --gpu: profile fitting in single precision, on the device, a batch of
    // boxes at a time; --gpu-emulate the same on the CPU. One pass only.
    const bool emulate_gpu = args.has("--gpu-emulate");
    bool use_gpu = emulate_gpu || args.has("-g") || args.has("--gpu");
    // The kernels have a panel of one grid (fit_device.hh), not its modules.
    if (use_gpu &&
        std::any_of(e.detector.panels.begin(), e.detector.panels.end(),
                    [](const Panel &p) { return p.modules != nullptr; })) {
      mxi::print("--gpu: the device's fit does not have the detector's modules "
                 "(--metrology); fitting on the CPU\n");
      use_gpu = false;
    }
    // A device takes each box's background as one number: the box's array of
    // it is filled only where it is read -- learning, a fit on the CPU, a box
    // saved (see IntegrateOptions::fill_background).
    integrate_options.fill_background = !(use_gpu && !save);
    if ((use_gpu || emulate_gpu) && args.has("--least-variance"))
      mxi::print("--least-variance is the CPU fit's: the device's keeps "
                 "0.001\n");
    if (use_gpu && !single_pass) {
      mxi::print("--gpu fits in one pass only; with --two-pass the fitting is "
                 "on the CPU\n");
      use_gpu = false;
    }
    const bool on_device =
        use_gpu && !emulate_gpu && fit_device_name() != nullptr;
    if (use_gpu && !emulate_gpu && !on_device) {
      // The emulation runs the kernel's algorithm, which recomputes each
      // pixel's cells for every slice -- cheap on a device, several times the
      // work on a CPU -- so without a device the fit is the CPU's own.
      mxi::print("--gpu: no usable device (%s); fitting on the CPU, in double "
                 "precision\n",
                 fit_device_unavailable_reason().c_str());
      use_gpu = false;
    } else if (on_device)
      mxi::print("Profile fitting on %s, in single precision\n",
                 fit_device_name());
    // A batch a lattice, each made on its own lattice's profile grid: the
    // device's batch carries one grid, and the lattices of a sweep have each
    // their own (docs/multi-lattice.md).
    std::vector<FitBatch> fit_batches;
    for (std::size_t l = 0; l < n_lattices; ++l)
      fit_batches.push_back(
          make_fit_batch(e, grids[l], integrate_options.gain));
    ThreadSeconds t_fit_batched, t_gpu_prepare, t_gpu_pack, t_gpu_device,
        t_gpu_slot;
    std::size_t gpu_boxes = 0;
    double gpu_bytes = 0.0;
    // Batches started on the device and not yet collected, oldest first.
    struct PendingFit {
      std::int32_t ticket;
      std::vector<std::size_t> rows;
    };
    std::deque<PendingFit> pending_fits;
    ThreadSeconds t_gpu_wait;
    const auto collect_oldest_fit = [&]() {
      PendingFit p = std::move(pending_fits.front());
      pending_fits.pop_front();
      std::vector<mxi::fitdev::FitF> fits;
      const double t0 = Timing::now();
      if (!fit_batch_collect(p.ticket, &fits))
        throw std::runtime_error("profile fitting on the device failed");
      t_gpu_wait.add(Timing::now() - t0);
      for (std::size_t n = 0; n < p.rows.size(); ++n) {
        // A device's fit that failed says only that: the reason is the
        // CPU's to give (a run without --gpu).
        ProfileFit fit = to_profile_fit(fits[n]);
        if (!fit.valid)
          fit.why = FitFailure::device;
        record_fit(p.rows[n], fit);
      }
    };
    const auto fit_on_gpu = [&](const std::vector<std::size_t> &all) {
      // A lattice at a time, each into its own batch; one lattice, all at once.
      for (std::size_t lattice = 0; lattice < n_lattices; ++lattice) {
        std::vector<std::size_t> which;
        if (n_lattices == 1) {
          which = all;
        } else {
          for (std::size_t k : all)
            if (planned[held_rows[k]].lattice == lattice)
              which.push_back(k);
        }
        FitBatch &fit_batch = fit_batches[lattice];
        const ReferenceProfiles &own = references[lattice];
        const GridSpec &own_grid = grids[lattice];
        const std::size_t chunk = 4096;
        // A batch's local references in one buffer, made once and written
        // over batch after batch: a vector a box had been some 10 GB of new
        // memory a run, faulted in page by page -- "preparing" 4.9 s on a
        // two-socket Xeon, 0.45 on an M4 Max (15 November). Packing copies
        // each into the batch before the next batch writes here.
        const std::size_t grid_size = own_grid.size();
        std::vector<double> local_store(chunk * grid_size);
        std::vector<std::uint8_t> local_ok(chunk), measured_foreground(chunk);
        for (std::size_t from = 0; from < which.size(); from += chunk) {
          const std::size_t to = std::min(which.size(), from + chunk);
          const double t_prepare = Timing::now();
          std::fill(local_ok.begin(), local_ok.end(), 0);
          std::fill(measured_foreground.begin(), measured_foreground.end(), 0);
          in_parallel(to - from, [&](std::size_t n) {
            Shoebox &box = held[which[from + n]];
            if (box.data.empty())
              return;
            const std::size_t row = held_rows[which[from + n]];
            const Prediction &q = *planned[row].prediction;
            // A saved box has its background, as fit_one gives it; the device
            // takes the background as one number, so otherwise it is not
            // written
            // -- four bytes a voxel for nothing.
            if (save)
              box.background.assign(box.size(),
                                    static_cast<float>(bmean.reals[row]));
            // Whether any foreground voxel was measured, for below. Here, where
            // every thread is at work: a box's mask read through, it was 0.28 s
            // of the main thread's alone on the 16M sweep.
            for (const std::uint8_t m : box.mask)
              if ((m & shoebox_mask::kForeground) &&
                  (m & shoebox_mask::kValid)) {
                measured_foreground[n] = 1;
                break;
              }
            local_ok[n] =
                profile_at(own, panel, static_cast<std::size_t>(q.panel),
                           q.px_fast, q.px_slow, q.z,
                           std::span<double>(local_store.data() + n * grid_size,
                                             grid_size));
          });
          const double t_packing = Timing::now();
          t_gpu_prepare.add(t_packing - t_prepare);
          clear_batch(&fit_batch);
          std::vector<std::size_t> in_batch;
          std::vector<BatchEntry> entries;
          for (std::size_t n = 0; n < to - from; ++n) {
            const Shoebox &box = held[which[from + n]];
            const std::size_t row = held_rows[which[from + n]];
            if (box.data.empty()) {
              failed(row, FitFailure::no_box);
              continue;
            }
            if (!local_ok[n]) {
              failed(row, FitFailure::no_reference);
              continue;
            }
            // No foreground voxel measured -- the reflection wholly in a gap
            // or masked: the CPU's fit says so (foreground_masked), and the
            // mask alone shows it, so it is said here too rather than sent to
            // fail on the device as "the device's fit failed" -- 49066 of
            // insulin's on a Quadro RTX 5000, which the CPU named (Graeme,
            // 14 November). The CPU would first say profile_off_foreground of
            // a box whose profile is also zero over the foreground, which
            // only the device knows here: rare, and named this way instead.
            if (!measured_foreground[n]) {
              failed(row, FitFailure::foreground_masked);
              continue;
            }
            const Prediction &q = *planned[row].prediction;
            entries.push_back(
                {&box, q.s1, q.phi, bmean.reals[row],
                 std::span<const double>(local_store.data() + n * grid_size,
                                         grid_size)});
            in_batch.push_back(row);
          }
          // A slot must be free before the batch can be packed into it.
          // Timed apart from the packing: waiting here is waiting for the
          // device, not packing (ferritin: "packing 4.1 s", the copy itself
          // a task a box).
          const double t_slot = Timing::now();
          if (on_device)
            while (static_cast<std::int32_t>(pending_fits.size()) >= kFitSlots)
              collect_oldest_fit();
          const double slot_wait = Timing::now() - t_slot;
          t_gpu_slot.add(slot_wait);
          add_to_batch(&fit_batch, entries, on_device);
          gpu_boxes += fit_batch.boxes.size();
          gpu_bytes +=
              static_cast<double>(fit_batch.voxels) * (sizeof(float) + 1) +
              static_cast<double>(fit_batch.reference_floats) * sizeof(float);
          const double t_device = Timing::now();
          t_gpu_pack.add(t_device - t_packing - slot_wait);
          // On a device the batch is started and not waited for: the threads go
          // back to reading frames while it fits, and its fits are collected
          // when a slot is wanted again or the last boxes are done. The GPU and
          // the CPU took turns before, each idle while the other worked.
          std::int32_t ticket = -1;
          if (on_device) {
            while (static_cast<std::int32_t>(pending_fits.size()) >= kFitSlots)
              collect_oldest_fit();
            ticket = fit_batch_submit(fit_batch);
          }
          if (ticket >= 0) {
            pending_fits.push_back({ticket, std::move(in_batch)});
          } else {
            const std::vector<mxi::fitdev::FitF> fits =
                fit_batch_emulated(fit_batch);
            for (std::size_t n = 0; n < in_batch.size(); ++n) {
              ProfileFit fit = to_profile_fit(fits[n]);
              if (!fit.valid)
                fit.why = FitFailure::device;
              record_fit(in_batch[n], fit);
            }
          }
          t_gpu_device.add(Timing::now() - t_device);
          t_fit_batched.add(Timing::now() - t_prepare);
        }
      }
    };

    // --fit-overlaps: each group's boxes kept as each is fitted alone, its
    // background as the fit takes it; when a group's last is in, its members
    // fitted together (fit_together), each with its own lattice's profile.
    // The results wait for the end, applied over the fits alone -- the
    // device's arrive when collected, which would overwrite them.
    struct OverlapHeld {
      std::size_t row;
      Shoebox box;
    };
    std::unordered_map<std::int32_t, std::vector<OverlapHeld>> overlap_held;
    std::vector<std::pair<std::size_t, ProfileFit>> overlap_results;
    std::vector<std::uint8_t> together_of(planned.size(), 0);
    std::size_t overlap_fitted_groups = 0, overlap_degenerate = 0,
                overlap_unfitted = 0;
    const auto hold_overlaps = [&](const std::vector<std::size_t> &now) {
      std::vector<std::int32_t> complete;
      for (std::size_t k : now) {
        const std::size_t row = held_rows[k];
        const std::int32_t g = overlap_group[row];
        if (g < 0)
          continue;
        OverlapHeld h{row, held[k]};
        h.box.background.assign(h.box.size(),
                                static_cast<float>(bmean.reals[row]));
        std::vector<OverlapHeld> &members = overlap_held[g];
        members.push_back(std::move(h));
        if (members.size() == group_size[static_cast<std::size_t>(g)])
          complete.push_back(g);
      }
      if (complete.empty())
        return;
      std::vector<std::vector<OverlapHeld> *> groups;
      for (std::int32_t g : complete)
        groups.push_back(&overlap_held.at(g));
      // 0 not fitted (no profile for a member), 1 fitted, 2 degenerate.
      std::vector<std::uint8_t> outcome(groups.size(), 0);
      std::vector<std::vector<ProfileFit>> fits(groups.size());
      in_parallel(groups.size(), [&](std::size_t c) {
        std::vector<OverlapMember> members;
        for (const OverlapHeld &h : *groups[c]) {
          const Prediction &q = *planned[h.row].prediction;
          const std::uint32_t lattice = planned[h.row].lattice;
          const std::vector<double> local = profile_at(
              references[lattice], panel, static_cast<std::size_t>(q.panel),
              q.px_fast, q.px_slow, q.z);
          if (local.size() != grids[lattice].size())
            return;
          OverlapMember m;
          m.box = &h.box;
          m.profile =
              profile_on_pixels(e, h.box, q.s1, q.phi, grids[lattice], local);
          if (m.profile.empty())
            return;
          members.push_back(std::move(m));
        }
        fits[c] = fit_together(members, integrate_options.gain);
        bool all = true;
        for (const ProfileFit &f : fits[c])
          all = all && f.valid;
        outcome[c] = all ? 1 : 2;
      });
      for (std::size_t c = 0; c < groups.size(); ++c) {
        const std::vector<OverlapHeld> &members = *groups[c];
        if (outcome[c] == 1) {
          ++overlap_fitted_groups;
          for (std::size_t m = 0; m < members.size(); ++m)
            overlap_results.emplace_back(members[m].row, fits[c][m]);
        } else if (outcome[c] == 2) {
          overlap_degenerate += members.size();
        } else {
          overlap_unfitted += members.size();
        }
      }
      for (std::int32_t g : complete)
        overlap_held.erase(g);
    };

    // Fit every held box whose scan blocks are all final -- or every one, at
    // the end -- in parallel, and let it go.
    const auto fit_ready = [&](bool everything) {
      most_held = std::max(most_held, held.size());
      double bytes = 0.0;
      for (const Shoebox &box : held)
        bytes += box_memory(box);
      for (const PixelCells &c : held_cells)
        bytes += static_cast<double>((c.start.size() + c.cell.size()) *
                                         sizeof(std::uint32_t) +
                                     c.hits.size() * sizeof(std::uint16_t));
      most_held_bytes = std::max(most_held_bytes, bytes);
      const std::int32_t ready = final_through();
      std::vector<std::size_t> now;
      for (std::size_t k = 0; k < held.size(); ++k)
        if (everything || waits_for[held_rows[k]] <= ready)
          now.push_back(k);
      // The last call collects every fit still on the device before the table
      // is written -- whether or not it has boxes of its own to fit, since
      // earlier calls have usually fitted them all.
      const auto collect_everything = [&]() {
        if (everything)
          while (!pending_fits.empty())
            collect_oldest_fit();
      };
      if (now.empty()) {
        collect_everything();
        return;
      }
      const double t0 = now_wall();
      if (use_gpu) {
        fit_on_gpu(now);
        collect_everything();
      } else
        in_parallel_by_worker(
            now.size(), [&](std::size_t n, std::size_t worker) {
              Shoebox &box = held[now[n]];
              // The fit writes the box's background; unless the box is saved,
              // in an array the thread lends to one box after another.
              if (!save)
                box.background.swap(fit_background[worker]);
              fit_one(held_rows[now[n]], box, &held_cells[now[n]]);
              if (!save)
                box.background.swap(fit_background[worker]);
            });
      t_fit += now_wall() - t0;
      if (fit_overlaps)
        hold_overlaps(now);
      // A box saved goes to the file, and the cells of the CPU's fits are
      // freed, on every thread; a box not saved leaves its arrays for another.
      if (save || !use_gpu)
        in_parallel(now.size(), [&](std::size_t n) {
          const std::size_t k = now[n];
          if (save) {
            to_dials_convention(&held[k]);
            saved[held_rows[k]] = std::move(held[k]);
          }
          held_cells[k] = PixelCells{};
        });
      std::vector<std::uint8_t> gone(held.size(), 0);
      for (std::size_t k : now)
        gone[k] = 1;
      // The rest closed up in place, in order.
      std::size_t kept = 0;
      for (std::size_t k = 0; k < held.size(); ++k) {
        if (gone[k]) {
          if (!save)
            pool.give(&held[k]);
          continue;
        }
        if (kept != k) {
          held[kept] = std::move(held[k]);
          held_rows[kept] = held_rows[k];
          held_cells[kept] = std::move(held_cells[k]);
        }
        ++kept;
      }
      held.resize(kept);
      held_rows.resize(kept);
      held_cells.resize(kept);
    };
    std::atomic<bool> learned_into_final{false};

    std::vector<Shoebox> active;
    // Memory, by what holds it, for --timing (Graeme, 22 November: 25 GB on
    // a crowded 900 images, a third of it accounted for). Sampled when a
    // chunk's boxes have just opened: each part's largest, and the three
    // together at their largest, with what each was then.
    struct MemorySample {
      double open = 0.0, held = 0.0, groups = 0.0;
      std::size_t n_open = 0, n_held = 0, n_groups = 0;
    };
    MemorySample memory_most, memory_together;
    // The process at the sample with the most resident: what the allocator
    // says of it, and so what lies outside the boxes.
    mxi::platform::MemoryNow memory_resident_most;
    double t_sampling = 0.0;
    const bool timing_on = args.has("--timing");
    const auto sample_memory = [&]() {
      if (!timing_on)
        return;
      const double t_start = now_wall();
      MemorySample now;
      for (const Shoebox &b : active)
        now.open += box_memory(b);
      now.n_open = active.size();
      for (const Shoebox &b : held)
        now.held += box_memory(b);
      for (const PixelCells &c : held_cells)
        now.held += static_cast<double>((c.start.size() + c.cell.size()) *
                                            sizeof(std::uint32_t) +
                                        c.hits.size() * sizeof(std::uint16_t));
      now.n_held = held.size();
      for (const auto &[g, members] : overlap_held)
        for (const OverlapHeld &m : members) {
          now.groups += box_memory(m.box);
          ++now.n_groups;
        }
      if (now.open > memory_most.open)
        memory_most.open = now.open, memory_most.n_open = now.n_open;
      if (now.held > memory_most.held)
        memory_most.held = now.held, memory_most.n_held = now.n_held;
      if (now.groups > memory_most.groups)
        memory_most.groups = now.groups, memory_most.n_groups = now.n_groups;
      if (now.open + now.held + now.groups >
          memory_together.open + memory_together.held + memory_together.groups)
        memory_together = now;
      // The allocator asked only where the process has grown by more than one
      // part in fifty since it last was. Asked at every sample, twice a chunk,
      // it was 0.4 s of a 6.9 s integration on Graeme's M5 Ultra, and counted
      // as "the chunks' rest" (29 December).
      const mxi::platform::MemoryNow process =
          mxi::platform::memory_now(/*allocator=*/false);
      if (process.resident > 1.02 * memory_resident_most.resident)
        memory_resident_most = mxi::platform::memory_now();
      t_sampling += now_wall() - t_start;
    };
    std::vector<std::size_t> active_rows;
    std::int32_t chunk_start = planned.empty() ? 0 : planned[0].bbox[4];
    // Progress, on a run long enough to want it, in images read from the first
    // box's to the last's: a bar on a terminal, a line each tenth of the way
    // otherwise (progress.hh); a bar each pass where there are two.
    const std::size_t progress_from =
        static_cast<std::size_t>(args.number("--progress-from", 100000));
    std::int32_t z_first = 0, z_last = 0;
    if (!planned.empty()) {
      z_first = planned.front().bbox[4];
      for (const auto &item : planned)
        z_last = std::max(z_last, item.bbox[5]);
    }
    std::optional<Progress> progress;
    if (planned.size() >= progress_from)
      progress.emplace("integrating", static_cast<double>(z_last - z_first),
                       "images");
    // Each panel's pixel positions (pixel_mm_table) made here, on every thread.
    // Asked for first from a box being built, on a pool thread, the table would
    // be made by that thread alone while the others waited for it.
    for (const Experiment &own : experiments)
      for (std::size_t k = 0; k < own.detector.size(); ++k)
        pixel_mm_table(own.detector[k]);
    for (const Experiment &other : other_models)
      for (std::size_t k = 0; k < other.detector.size(); ++k)
        pixel_mm_table(other.detector[k]);
    t_plan = now_wall() - t_plan_start;
    while (at < planned.size() || !active.empty()) {
      if (active.empty() && at < planned.size()) {
        chunk_start = std::max(chunk_start, planned[at].bbox[4]);
      }
      const std::int32_t chunk_limit =
          chunk_start + static_cast<std::int32_t>(window);
      // Open everything starting before the chunk's end -- capped by
      // --max-boxes, but never part way through the boxes of one frame, and
      // when the cap bites the chunk ENDS where opening stopped. Otherwise a
      // box not yet opened would miss the frames the chunk reads.
      std::size_t stop = at;
      while (stop < planned.size() && planned[stop].bbox[4] < chunk_limit) {
        if (stop - at >= max_boxes && planned[stop].bbox[4] > chunk_start)
          break;
        ++stop;
      }
      const std::int32_t chunk_end =
          (stop < planned.size() && planned[stop].bbox[4] < chunk_limit)
              ? planned[stop].bbox[4]
              : chunk_limit;
      const std::size_t opening = stop - at;

      // The new boxes, built in parallel: this is the mask, and it was 46
      // seconds before it was.
      const double t_open_start = now_wall();
      const std::size_t first_new = active.size();
      active.resize(first_new + opening);
      active_rows.resize(first_new + opening);
      // In two phases, timed apart (--timing): every new box built, then each
      // marked with its neighbours' foregrounds. Each box writes only itself.
      // (Reusing a neighbour's foreground from its own box, rather than
      // computing it again over where they meet, made ferritin's opening
      // slower, 10.3 s to 11.6: undone.)
      std::vector<std::uint8_t> built(opening, 0);
      const double t_build_start = now_wall();
      in_parallel(opening, [&](std::size_t i) {
        active_rows[first_new + i] = at + i;
        BoxRejection ignored = BoxRejection::kNone;
        Shoebox &box = active[first_new + i];
        const std::uint32_t own = planned[at + i].lattice;
        if (!save) {
          const std::int32_t *bbox = planned[at + i].bbox;
          pool.take(static_cast<std::size_t>(bbox[1] - bbox[0]) *
                        static_cast<std::size_t>(bbox[3] - bbox[2]) *
                        static_cast<std::size_t>(bbox[5] - bbox[4]),
                    &box);
        }
        // Not cleared: every voxel is written from the frames before anything
        // reads it -- the box lies on the scan's frames and the panel, and a
        // frame that cannot be read stops the run (below).
        if (build_shoebox(experiments[own], *planned[at + i].prediction,
                          lattice_masks[own], &box, &ignored,
                          /*zero_pixels=*/false)) {
          built[i] = 1;
        }
      });
      pool.done();
      t_build += now_wall() - t_build_start;
      const double t_mark_start = now_wall();
      in_parallel(opening, [&](std::size_t i) {
        Shoebox &box = active[first_new + i];
        if (built[i]) {
          for (std::uint32_t j : neighbours[at + i]) {
            if (j < planned.size()) {
              mark_overlapped(
                  experiments[planned[j].lattice], *planned[j].prediction,
                  lattice_masks[planned[j].lattice], planned[j].bbox, &box);
            } else {
              const Other &o = others[j - planned.size()];
              mark_overlapped(other_models[o.lattice], *o.prediction,
                              other_masks[o.lattice], o.bbox, &box);
            }
          }
        }
      });
      t_mark += now_wall() - t_mark_start;
      at = stop;
      t_open += now_wall() - t_open_start;
      most_open = std::max(most_open, active.size());
      sample_memory();

      // Which open boxes each of THIS chunk's frames touches.
      std::map<std::int32_t, std::vector<std::size_t>> touching;
      for (std::size_t i = 0; i < active.size(); ++i) {
        const std::int32_t lo = std::max(active[i].bbox[4], chunk_start);
        const std::int32_t hi = std::min(active[i].bbox[5], chunk_end);
        for (std::int32_t z = lo; z < hi; ++z)
          touching[z].push_back(i);
      }
      std::vector<std::int32_t> frame_numbers;
      frame_numbers.reserve(touching.size());
      for (const auto &entry : touching)
        frame_numbers.push_back(entry.first);

      // Fetch, decompress and fill, in parallel over frames. Each frame writes
      // only its own z plane of each box it touches, so two frames of one box
      // never touch the same voxel.
      std::atomic<std::size_t> frames_done{0};
      std::atomic<std::size_t> bad_here{0};
      std::atomic<std::size_t> overloaded_here{0};
      std::atomic<std::size_t> unread{0};
      std::atomic<std::int32_t> first_unread{-1};
      std::vector<double> fetch_by_thread(std::max<std::size_t>(workers, 1),
                                          0.0);
      std::vector<double> decompress_by_thread(fetch_by_thread.size(), 0.0);
      std::vector<double> fill_by_thread(fetch_by_thread.size(), 0.0);
      const double t_region_start = now_wall();
      if (readers.size() < fetch_by_thread.size())
        readers.resize(fetch_by_thread.size());
      if (raw_frames.size() < fetch_by_thread.size()) {
        raw_frames.resize(fetch_by_thread.size());
        frame_pixels.resize(fetch_by_thread.size());
      }
      in_parallel_by_worker(
          frame_numbers.size(), [&](std::size_t which, std::size_t worker) {
            // The worker's reader, for this run's images (`readers`), and
            // its TIMING lane, both by the worker number, unique within a call.
            const std::size_t slot = worker % fetch_by_thread.size();
            std::unique_ptr<mxi::series::Reader> &mine = readers[slot];
            if (!mine)
              mine = images->reader();
            const std::int32_t z = frame_numbers[which];
            if (z < 0 || static_cast<std::size_t>(z) >= keys.size())
              return;
            mxi::series::Frame &raw = raw_frames[slot]; // the worker's own
            const double t0 = now_wall();
            if (!mine->read(keys[static_cast<std::size_t>(z)], &raw)) {
              // A frame the writer never received: an unallocated chunk.
              // Counted, because a shoebox that spans it is missing a slice and
              // will integrate low, and silently dropping it leaves "frames
              // read" less than the number of images with no explanation.
              unread.fetch_add(1);
              std::int32_t none = -1;
              first_unread.compare_exchange_strong(none, z);
              return;
            }
            const double t1 = now_wall();
            const std::size_t height = static_cast<std::size_t>(raw.height);
            const std::size_t width = static_cast<std::size_t>(raw.width);
            const std::size_t bytes =
                mxi::decompress::frame_bytes(height, width, raw.bit_depth);
            // The worker's buffer, grown once to a frame and reused: resize
            // to the size it has already is nothing, and decompression
            // writes every byte, so nothing need be cleared.
            std::vector<std::uint8_t> &pixels = frame_pixels[slot];
            pixels.resize(bytes);
            mxi::decompress::image(raw.data, raw.algorithm, raw.bit_depth,
                                   height, width, {pixels.data(), bytes});
            mxi::series::apply_pixel_mask(raw, {pixels.data(), bytes});
            const double t2 = now_wall();
            frames_done.fetch_add(1);

            const auto fill = [&](auto typed) {
              using Pixel = decltype(typed);
              const Pixel *const raw_pixels =
                  reinterpret_cast<const Pixel *>(pixels.data());
              // The panel's trusted range in this width's counts: a count
              // above it is an overload, below it no measurement.
              const TrustedCounts<Pixel> trusted =
                  trusted_counts<Pixel>(panel.trusted_min, panel.trusted_max);
              FillCounts filled;
              for (std::size_t i : touching[z]) {
                Shoebox &box = active[i];
                if (box.data.empty())
                  continue;
                const std::int32_t zi = z - box.bbox[4];
                const std::size_t nx = static_cast<std::size_t>(box.nx());
                for (std::int32_t y = 0; y < box.ny(); ++y) {
                  // A row of the box is a run of the frame's row: converted
                  // in one loop with no branch, which the compiler makes SIMD,
                  // then checked for bad pixels by an OR across it, also SIMD,
                  // and only a row that has one -- rare -- gone over again. A
                  // pixel at a time, with a branch each, filling was two
                  // thirds of reading dense data.
                  const Pixel *const from =
                      raw_pixels +
                      static_cast<std::size_t>(box.bbox[2] + y) * width +
                      static_cast<std::size_t>(box.bbox[0]);
                  float *const to = box.data.data() + box.at(0, y, zi);
                  std::uint8_t *const mask = box.mask.data() + box.at(0, y, zi);
                  // Both markers, the bad pixel's and the tile join's, and
                  // counts outside the trusted range: fill_row.hh.
                  filled += fill_row(from, nx, to, mask, trusted);
                }
              }
              bad_here.fetch_add(filled.bad);
              overloaded_here.fetch_add(filled.overloaded);
            };
            if (raw.bit_depth == 16) {
              fill(std::uint16_t{});
            } else if (raw.bit_depth == 32) {
              fill(std::uint32_t{});
            } else {
              throw std::runtime_error("unsupported bit depth " +
                                       std::to_string(raw.bit_depth));
            }
            const double t3 = now_wall();
            fetch_by_thread[slot] += t1 - t0;
            decompress_by_thread[slot] += t2 - t1;
            fill_by_thread[slot] += t3 - t2;
          });
      t_region += now_wall() - t_region_start;
      frames_read += frames_done.load();
      bad_pixels += bad_here.load();
      overloaded_pixels += overloaded_here.load();
      // A frame the writer never received -- an unallocated chunk. Its
      // boxes would be part-filled, and their pixels are not cleared to
      // make that a slice of zeros: so the run stops. Graeme has never seen
      // an NXmx file with one, over a great deal of data, and would rather
      // mxi said so than integrated around it (13 November).
      if (unread.load() > 0) {
        const std::size_t n = unread.load();
        mxi::eprint(
            "mxi integrate: image %d of %s could not be read: the "
            "file has no data for it, a frame the detector's writer "
            "never received%s. The shoeboxes spanning it cannot be "
            "integrated, so this stops here.\n",
            first_unread.load() + 1, image_path.c_str(),
            n > 1 ? (", and " + std::to_string(n - 1) + " more like it near it")
                        .c_str()
                  : "");
        return 1;
      }
      // Only frames the series has. A box can reach past the last image, and
      // counting frames that cannot be read made a slice of 300 frames read
      // twice report "356 wanted, each read 1.69 times" instead of 2.00.
      for (const auto &entry : touching) {
        if (entry.first >= 0 &&
            static_cast<std::size_t>(entry.first) < keys.size()) {
          wanted.insert(entry.first);
        }
      }
      // Thread-seconds, summed over threads, NOT the busiest thread's share.
      //
      // Reporting the busiest thread per phase gave fetching 77.1 per cent and
      // decompressing 47.4 per cent of the same run: both are wall clock
      // inside one parallel region, they overlap, and the percentages summed
      // to 124. Thread-seconds are additive and comparable with each other,
      // and the region's own wall clock is reported beside them so the
      // difference between work and waiting is visible.
      const auto summed = [](const std::vector<double> &v) {
        double all = 0.0;
        for (double x : v)
          all += x;
        return all;
      };
      t_fetch += summed(fetch_by_thread);
      t_decompress += summed(decompress_by_thread);
      t_fill += summed(fill_by_thread);

      // Close what is finished: every frame a box spans is now filled.
      std::vector<Shoebox> boxes;
      std::vector<std::size_t> rows;
      {
        std::size_t closing = 0;
        for (const Shoebox &box : active)
          closing += box.bbox[5] <= chunk_end ? 1 : 0;
        boxes.reserve(closing);
        rows.reserve(closing);
        std::size_t staying = 0; // closed up in place, in order
        for (std::size_t i = 0; i < active.size(); ++i) {
          if (active[i].bbox[5] <= chunk_end) {
            boxes.push_back(std::move(active[i]));
            rows.push_back(active_rows[i]);
          } else {
            if (staying != i) {
              active[staying] = std::move(active[i]);
              active_rows[staying] = active_rows[i];
            }
            ++staying;
          }
        }
        active.resize(staying);
        active_rows.resize(staying);
      }
      const std::size_t count = boxes.size();
      if (progress)
        progress->update(static_cast<double>(chunk_end - z_first));
      chunk_start = chunk_end;
      // Which of this chunk's boxes one pass holds for fitting: their release
      // saves them, not the save below.
      std::vector<bool> moved_to_held(count, false);
      std::vector<PixelCells> cells_of;

      if (pass == 0) {
        // Integrate, in parallel over boxes.
        const double t_close_start = now_wall();
        in_parallel(count, [&](std::size_t i) {
          if (boxes[i].data.empty())
            return;
          close(rows[i], &boxes[i]);
        });
        t_integrate += now_wall() - t_close_start;

        // Learn from the ones worth learning from, in parallel.
        //
        // The transform is the cost and it is per reflection with nothing
        // shared; only the accumulation into a cell's profile is shared, and
        // that is a few hundred adds against a few hundred thousand
        // multiplies. So each thread keeps its own set of profiles and they
        // are added together at the end -- which also makes the result
        // independent of the thread count, since addition of the same numbers
        // in a different order is the only thing that changes.
        if (fitting) {
          const double t0 = now_wall();
          // FIXED BLOCKS, NOT THREADS. The closing reflections are cut into a
          // fixed number of blocks by index, each summed in index order by one
          // task into its own partial, and the partials added in block order.
          // Which thread runs a block is left to the scheduler and changes
          // nothing: every addition happens in the same order on every run,
          // whatever the thread count. Refinement's reduction already worked
          // this way.
          //
          // It replaced partials per thread, which were a data race (see
          // in_parallel_by_worker) and, even without the race, added in an
          // order the scheduler chose: two four-thread runs differed by 3.6e-11
          // in intensity.prf.value.
          //
          // Sixteen blocks bounds the parallelism of this phase at sixteen,
          // which is a few per cent of a run, and costs sixteen partial sets of
          // profiles: about two megabytes each at 324 cells.
          constexpr std::size_t kBlocks = 16;
          const std::size_t blocks =
              std::min(kBlocks, std::max<std::size_t>(count, 1));
          // The cells each box's transform computes, kept for its fit where
          // that is the CPU's; a device computes its own.
          const bool keep_cells = single_pass && !use_gpu;
          cells_of.assign(keep_cells ? count : 0, PixelCells{});
          // Each lattice's own, learned from its own reflections alone.
          // Each partial set's cells empty, made as a reflection reaches one:
          // a chunk's reflections touch only the scan blocks about its frames.
          // Every partial a full copy, zeroed and summed back each chunk, had
          // cost cells x 16 x chunks -- on 3600 degrees, 9000 cells of 13^3,
          // 2.5 GB copied 563 times: 112 of 238 s (Graeme's 36000 images).
          std::vector<std::vector<ReferenceProfiles>> partial(n_lattices);
          for (std::size_t l = 0; l < n_lattices; ++l) {
            std::vector<std::vector<double>> data;
            std::swap(data, references[l].profile);
            ReferenceProfiles shell = references[l]; // no profile data
            std::swap(data, references[l].profile);
            shell.profile.assign(references[l].profile.size(), {});
            std::fill(shell.spots.begin(), shell.spots.end(), 0);
            partial[l].assign(blocks, shell);
          }
          std::atomic<std::size_t> learned{0};
          in_parallel(blocks, [&](std::size_t b) {
            const std::size_t first = b * count / blocks;
            const std::size_t last = (b + 1) * count / blocks;
            for (std::size_t i = first; i < last; ++i) {
              if (boxes[i].data.empty())
                continue;
              const std::size_t row = rows[i];
              const double signal = isum.reals[row];
              const double sigma = std::sqrt(std::max(ivar.reals[row], 1e-12));
              if (!(signal > least_signal * sigma))
                continue;
              if (part_column.reals[row] < 0.99)
                continue;
              // Not from a reflection with a neighbour over its foreground.
              if ((flags.ints[row] & flag::kOverlappedFg) != 0)
                continue;
              // Nor from one with a count above the trusted range: the pixels
              // missing are the core of the spot, not a tail, and a profile
              // learned around them would be flat-topped where every other
              // reflection's fit leans on it.
              if ((flags.ints[row] & flag::kOverloaded) != 0)
                continue;
              const Prediction &q = *planned[row].prediction;
              const std::uint32_t lattice = planned[row].lattice;
              // The background as integrate_shoebox fitted it, where the
              // device's path left the box's array unfilled.
              // By the option, not by the array's size: build_shoebox makes the
              // array, of zeros, so its size says nothing.
              if (!integrate_options.fill_background)
                boxes[i].background.assign(
                    boxes[i].size(), static_cast<float>(bmean.reals[row]));
              const Transformed t =
                  transform_shoebox(e, boxes[i], q.s1, q.phi, grids[lattice],
                                    keep_cells ? &cells_of[i] : nullptr);
              if (!t.valid || t.outside > 0.05)
                continue;
              const std::size_t region =
                  reference.region_of(panel, static_cast<std::size_t>(q.panel),
                                      q.px_fast, q.px_slow, q.z);
              // Never into a block already final: that would mean the rule
              // for when a block is complete was wrong, and the one pass's
              // answer no longer the two passes'.
              if (single_pass &&
                  block_of_cell(reference, region) <= finalised_through)
                learned_into_final.store(true);
              if (add_reference(&partial[lattice][b], region, t))
                learned.fetch_add(1);
            }
          });
          for (std::size_t l = 0; l < n_lattices; ++l) {
            ReferenceProfiles &own = references[l];
            for (const ReferenceProfiles &r : partial[l]) {
              for (std::size_t g = 0; g < own.profile.size(); ++g) {
                if (r.profile[g].empty())
                  continue; // untouched: nothing to add
                for (std::size_t k = 0; k < own.profile[g].size(); ++k)
                  own.profile[g][k] += r.profile[g][k];
                own.spots[g] += r.spots[g];
              }
            }
          }
          references_used += learned.load();
          t_transform += now_wall() - t0;
          if (learned_into_final.load())
            throw std::logic_error(
                "a reflection learned into a scan block already final: the "
                "one pass's rule for when a block is complete is wrong");
        }
        if (single_pass) {
          // Held until the blocks its profile comes from are final, without
          // its background: the fit puts the GLM's mean back, as the second
          // pass did. Then every block whose boxes have all closed is
          // finalised, and whatever that makes ready is fitted and let go.
          for (std::size_t i = 0; i < count; ++i) {
            if (boxes[i].data.empty())
              continue;
            if (save)
              Voxels().swap(boxes[i].background);
            else
              pool.give_background(&boxes[i]);
            held.push_back(std::move(boxes[i]));
            held_rows.push_back(rows[i]);
            held_cells.push_back(i < cells_of.size() ? std::move(cells_of[i])
                                                     : PixelCells{});
            moved_to_held[i] = true;
          }
          finalise_closed(chunk_end);
          sample_memory(); // the boxes held at their most, before fitting
          fit_ready(false);
        }
      } else {
        // Fit, in parallel over boxes: each writes only its own row.
        const double t0 = now_wall();
        in_parallel(
            count, [&](std::size_t i) { fit_one(rows[i], boxes[i], nullptr); });
        t_fit += now_wall() - t0;
      }

      if (save) {
        for (std::size_t i = 0; i < count; ++i) {
          if (moved_to_held[i])
            continue;
          // Into DIALS' convention before it goes to the file.
          //
          // Here a bad pixel keeps its region flag and loses only Valid, so
          // the profile fit can tell a foreground voxel with nothing in it
          // from one that was never foreground -- which is what lets a
          // reflection crossing a module gap keep its intensity. DIALS' own
          // mask calculator sets Foreground and Background only on voxels that
          // are already Valid, so a region bit without Valid never occurs
          // there, and a table carrying them was rejected as an invalid
          // structure. The file is DIALS' format and follows DIALS'
          // convention: a voxel with no measurement is zero, as the spot
          // finder has always written it.
          to_dials_convention(&boxes[i]);
          saved[rows[i]] = std::move(boxes[i]);
        }
      } else {
        // Those not held: every box of two passes, and any never built.
        for (Shoebox &box : boxes)
          pool.give(&box);
      }
      if (at >= planned.size() && active.empty() && pass == 0 && fitting) {
        // Between the passes -- or, in one pass, at the end of the scan: the
        // profiles are what they are going to be.
        if (single_pass) {
          finalise_closed(std::numeric_limits<std::int32_t>::max());
          for (std::size_t l = 0; l < n_lattices; ++l) {
            for (std::int32_t w : waiting_empty[l])
              finalise_block(
                  &references[l], w, 10,
                  std::vector<double>(references[l].spec.size(), 0.0));
            waiting_empty[l].clear();
            references[l].finalised = true;
          }
        } else {
          for (ReferenceProfiles &own : references)
            finalise_reference(&own);
        }
        // Each lattice's: one lattice to the path given, several each to the
        // path its own sweep's run would have had.
        for (std::size_t l = 0; l < n_lattices; ++l) {
          const ReferenceProfiles &own = references[l];
          const GridSpec &grid = grids[l];
          const std::string given = args.value("--save-profiles", "");
          std::string profile_path = given;
          if (!given.empty() && n_lattices > 1) {
            // As integrate_several names a sweep's: its number before the
            // extension.
            const std::size_t slash = given.find_last_of('/');
            const std::size_t dot = given.find_last_of('.');
            const bool has_ext = dot != std::string::npos &&
                                 (slash == std::string::npos || dot > slash);
            profile_path = has_ext ? given.substr(0, dot) + "_" +
                                         std::to_string(l) + given.substr(dot)
                                   : given + "_" + std::to_string(l);
          }
          if (!profile_path.empty()) {
            std::FILE *f = std::fopen(profile_path.c_str(), "w");
            if (f == nullptr) {
              mxi::eprint("mxi integrate: cannot write %s\n",
                          profile_path.c_str());
            } else {
              // Plain text, one profile a block, because the thing that reads
              // this is a person with a plotting script and not a program
              // that needs a format.
              std::fprintf(f, "# reference profiles\n");
              std::fprintf(f, "side %d\n", grid.side());
              std::fprintf(f, "sigma_b %.9g\n", grid.sigma_d);
              std::fprintf(f, "sigma_m %.9g\n", grid.sigma_m);
              std::fprintf(f, "half_width %.9g\n", grid.half_width);
              std::fprintf(f, "divisions %d\n", own.divisions);
              std::fprintf(f, "blocks %d\n", own.blocks);
              std::fprintf(f, "panels %zu\n", own.panels);
              for (std::size_t r = 0; r < own.profile.size(); ++r) {
                std::fprintf(f, "profile %zu spots %zu\n", r, own.spots[r]);
                for (double v : own.profile[r])
                  std::fprintf(f, "%.9g\n", v);
              }
              std::fclose(f);
              mxi::print("wrote %s\n", profile_path.c_str());
            }
          }
          // How many reflections this lattice learned from: its own regions'
          // count, summed; one lattice, the run's.
          const auto learned_by = [&](std::size_t lattice) {
            if (n_lattices == 1)
              return references_used;
            std::size_t sum = 0;
            for (std::size_t n : references[lattice].spots)
              sum += n;
            return sum;
          };
          std::size_t empty = 0;
          for (std::size_t r = 0; r < own.spots.size(); ++r) {
            if (own.spots[r] < 10)
              ++empty;
          }
          if (n_lattices > 1)
            detail("Lattice %zu: ", l + 1);
          detail("Reference profiles: %zu learned from %zu reflections (%zu of "
                 "%zu regions borrowed their scan block's detector average)\n",
                 own.region_count() - empty, learned_by(l), empty,
                 own.region_count());
        }
        if (references_used == 0) {
          mxi::eprint("mxi integrate: nothing to learn profiles from, so no "
                      "profile fitting: lower --reference-signal or check the "
                      "summation\n");
          // Nothing learned, so nothing fitted: what one pass held goes out
          // as it was, as the two passes' first pass left it.
          if (single_pass && save)
            for (std::size_t k = 0; k < held.size(); ++k) {
              held[k].background.assign(
                  held[k].size(),
                  static_cast<float>(bmean.reals[held_rows[k]]));
              to_dials_convention(&held[k]);
              saved[held_rows[k]] = std::move(held[k]);
            }
        } else if (single_pass) {
          sample_memory();
          fit_ready(true);
          if (fit_overlaps) {
            // Each overlapped reflection's fit together over its fit alone --
            // a failure alone uncounted where together it was fitted.
            std::size_t replaced = 0;
            for (const auto &[row, fit] : overlap_results) {
              if (!fit.valid)
                continue;
              if (failure_of[row] != 0) {
                counter_for(static_cast<FitFailure>(failure_of[row]))
                    ->fetch_sub(1, std::memory_order_relaxed);
                failure_of[row] = 0;
              }
              record_fit(row, fit);
              together_of[row] = 1;
              // The summed intensity without its neighbours' counts, its
              // variance with what taking them off adds -- never below its
              // variance with no signal.
              if (fit.neighbours != 0.0) {
                isum.reals[row] -= fit.neighbours;
                ivar.reals[row] =
                    std::max(ivar.reals[row] + fit.neighbours_variance,
                             ivar_bg.reals[row]);
              }
              ++replaced;
            }
            mxi::print("Fitted together: %zu reflections in %zu groups",
                       replaced, overlap_fitted_groups);
            if (overlap_degenerate > 0)
              mxi::print("; %zu whose profiles could not be told apart, each "
                         "fitted alone",
                         overlap_degenerate);
            if (overlap_unfitted > 0)
              mxi::print("; %zu with no profile for a member, each alone",
                         overlap_unfitted);
            mxi::print("\n");
          }
        } else {
          pass = 1;
          at = 0;
          chunk_start = planned.empty() ? 0 : planned[0].bbox[4];
          if (progress) {
            progress->finish();
            progress.emplace("fitting", static_cast<double>(z_last - z_first),
                             "images");
          }
          continue;
        }
      }
    }
    const double t_summary_start = now_wall();
    t_loop = t_summary_start - t_plan_start - t_plan;
    if (progress)
      progress->finish();
    if (save)
      shoebox_bytes = encode_shoeboxes(saved);

    // What a user reads to judge the run: the summaries dials.integrate
    // prints, against resolution and overall, from the columns just written.
    std::optional<IntegrationSummary> integration_summary;
    {
      SummaryInput summary;
      const std::size_t n = planned.size();
      summary.d.assign(d_column.reals.begin(), d_column.reals.begin() + n);
      summary.flags.assign(flags.ints.begin(), flags.ints.begin() + n);
      summary.intensity_sum.assign(isum.reals.begin(), isum.reals.begin() + n);
      summary.variance_sum.assign(ivar.reals.begin(), ivar.reals.begin() + n);
      summary.intensity_prf.assign(iprf.reals.begin(), iprf.reals.begin() + n);
      summary.variance_prf.assign(iprf_var.reals.begin(),
                                  iprf_var.reals.begin() + n);
      summary.profile_correlation.assign(prf_cc.reals.begin(),
                                         prf_cc.reals.begin() + n);
      summary.background.assign(bmean.reals.begin(), bmean.reals.begin() + n);
      summary.partiality.assign(part_column.reals.begin(),
                                part_column.reals.begin() + n);
      summary.res_fast.resize(n);
      summary.res_slow.resize(n);
      // The OBSERVED centre against the prediction, over reflections that were
      // detected -- which is what dials.integrate's RMSD XY is, so the two can
      // be read side by side. Not xyzres.px: that is the unclipped centre,
      // honest about its noise and so twice as scattered for weak spots
      // (0.544 px against 0.267 on a 300 image insulin sweep, where DIALS gave
      // about 0.25). It is the right thing for judging predicted positions,
      // and the wrong one for a column people will set beside DIALS'.
      // xyzres.px being NaN is what says a reflection was not detected, since
      // xyzobs.px falls back to the prediction and would read as perfect.
      const double nan = std::numeric_limits<double>::quiet_NaN();
      for (std::size_t i = 0; i < n; ++i) {
        // Over reflections integrated by summation, as DIALS reports it: one
        // crossing a module gap has a centre pulled off by the gap, which
        // took the overall figure from 0.267 px to 0.343.
        const bool detected = std::isfinite(res_px.reals[i * 3 + 0]) &&
                              (flags.ints[i] & flag::kIntegratedSum) != 0;
        summary.res_fast[i] =
            detected ? obs_px.reals[i * 3 + 0] - cal_px.reals[i * 3 + 0] : nan;
        summary.res_slow[i] =
            detected ? obs_px.reals[i * 3 + 1] - cal_px.reals[i * 3 + 1] : nan;
      }
      integration_summary = summarise(summary, 10);
      print_summary(mxi::Stream::out, *integration_summary);
    }
    mxi::print("\n");

    if (save) {
      Table::Opaque column;
      column.type = "Shoebox<>";
      column.rows = planned.size();
      mxi::print("Shoeboxes kept: %.1f MB\n", shoebox_bytes.size() / 1e6);
      column.bytes = std::move(shoebox_bytes);
      out.set_opaque("shoebox", std::move(column));
    }
    {
      // Why each reflection was not profile fitted, 0 if it was: FitFailure's
      // codes, for mxeq failures. DIALS ignores a column it does not know.
      Column &why = out.int_column("profile.failure", "int", 1);
      for (std::size_t r = 0; r < planned.size(); ++r)
        why.ints[r] = failure_of[r];
    }
    if (fit_overlaps) {
      // 1 where the profile-fitted intensity is from a fit together with the
      // reflections its foreground overlaps (--fit-overlaps).
      Column &together = out.int_column("profile.fitted_together", "int", 1);
      for (std::size_t r = 0; r < planned.size(); ++r)
        together.ints[r] = together_of[r];
    }
    for (std::size_t i = 0; i < whole.size(); ++i)
      if (!whole[i].identifier.empty())
        out.identifiers[i] = whole[i].identifier;

    {
      const std::size_t lost = prf_no_box + prf_no_reference + prf_no_pixels +
                               prf_off_foreground + prf_masked +
                               prf_degenerate + prf_device + prf_too_little;
      if (lost > 0 && fitting) {
        mxi::print("Not profile fitted, %zu, and why:\n", lost);
        const auto line = [](std::size_t n, const char *why) {
          if (n > 0)
            mxi::print("  %10zu  %s\n", n, why);
        };
        line(prf_no_box, "the box was rejected before fitting");
        line(prf_no_reference,
             "no reference profile for its place and scan block");
        line(prf_no_pixels, "the profile could not be carried onto its pixels");
        line(prf_off_foreground,
             "the profile zero over the whole foreground: off its box");
        line(prf_masked,
             "none of the foreground measured: wholly in a gap, say");
        line(prf_degenerate, "the least squares had no solution");
        line(prf_device, "the device's fit failed (without --gpu says why)");
        char cut[96];
        std::snprintf(cut, sizeof cut,
                      "under %.2f of the profile measured (--least-measured)",
                      least_measured);
        line(prf_too_little, cut);
        mxi::print("\n");
      }
    }

    // The reflections, and the models integrated with, carrying the profile
    // model used -- what the next program reads -- into the .rflx, or the pair
    // if asked for (docs/rflx.md).
    {
      const double t_write_start = now_wall();
      t_summary = t_write_start - t_summary_start;
      ExperimentList written = experiments;
      written.profile.present = true;
      written.profile.sigma_b = sigma_b;
      written.profile.sigma_m = sigma_m;
      written.profile.n_sigma = mask_options.n_sigma;
      written.profiles.clear();
      if (n_lattices > 1)
        for (const MaskOptions &own : lattice_masks) {
          ProfileBlock b;
          b.present = true;
          b.sigma_b = own.sigma_d;
          b.sigma_m = own.sigma_m;
          b.n_sigma = own.n_sigma;
          written.profiles.push_back(b);
        }
      written = whole_again(whole, views, written);
      const rflx::Outputs outputs = rflx::outputs(args, "integrated");
      const json::Value document = experiments_to_json(written);
      Summary processing("mxi_integrate", args.positional[0]);
      {
        std::vector<json::Value> l_n, l_b, l_m, l_sigma;
        for (std::size_t l = 0; l < n_lattices; ++l) {
          l_n.push_back(json::Value(static_cast<std::int64_t>(l + 1)));
          l_b.push_back(json::Value(lattice_masks[l].sigma_d));
          l_m.push_back(json::Value(lattice_masks[l].sigma_m));
          l_sigma.push_back(json::Value(lattice_masks[l].n_sigma));
        }
        processing.table(
            "profile_model",
            {"lattice", "sigma_b_deg", "sigma_m_deg", "foreground_sigma"},
            {l_n, l_b, l_m, l_sigma});
        processing.set("reflections",
                       json::Value(static_cast<std::int64_t>(planned.size())));
        if (integration_summary)
          add_integration_tables(processing, *integration_summary);
        add_overlap_count(processing, out);
      }
      const json::Value processing_document = processing.document();
      rflx::write_outputs(outputs, &document, &out, "mxi_integrate",
                          &processing_document);
      t_write = now_wall() - t_write_start;
      // One run of several (--sweep-run: a sweep from integrate_sweeps, a
      // lattice from integrate_several): its files are scratch, made and
      // removed inside the program, so its figures are said, not their names;
      // the whole's own line names what was written.
      if (args.has("--sweep-run"))
        mxi::print("Integrated %zu reflections\n", planned.size());
      else
        mxi::print("Wrote %zu reflections, and the models with the profile "
                   "model, to %s\n",
                   planned.size(), rflx::describe(outputs).c_str());
    }

    if (args.has("--timing")) {
      Timing timing(true, t_start);
      timing.add("the profile model", t_profile);
      timing.add("the indexed spots read", t_model_read, 1);
      timing.add("spots chosen, samples taken", t_model_select, 1);
      timing.add("sigma_b", t_model_b, 1);
      timing.add("sigma_m", t_model_m, 1);
      timing.add("prediction", t_predict);
      timing.add("bounding boxes", t_boxes);
      timing.add("overlaps, and planning", t_plan);
      timing.add("sorting", t_plan_sort, 1);
      timing.add("the tiles", t_plan_tiles, 1);
      timing.add("finding neighbours", t_plan_look, 1);
      timing.add("overlapping pairs", t_plan_meet, 1);
      timing.add("the groups", t_plan_groups, 1);
      timing.add("opening shoeboxes", t_open);
      timing.add("reading frames, wall", t_region);
      timing.add("background and summation", t_integrate);
      timing.add("learning profiles", t_transform);
      timing.add("profile fitting", t_fit);
      // t_transform and t_fit are counted inside the loop too, with the
      // phases above them; "the chunks' rest" is the loop's wall less all.
      const double in_loop =
          t_open + t_region + t_integrate + t_transform + t_fit + t_sampling;
      if (t_loop > in_loop)
        timing.add("the chunks' rest", t_loop - in_loop);
      timing.add("measuring memory, for --timing", t_sampling);
      timing.add("the summary, and the table", t_summary);
      timing.add("writing", t_write);
      timing.report(mxi::Stream::out);
      const auto per = [&](double seconds) {
        return t_region > 0.0 ? seconds / t_region : 0.0;
      };
      mxi::print("  %zu threads, chunks of %zu frames, at most %zu boxes "
                 "opened a chunk, %zu "
                 "open at once\n",
                 workers, window, max_boxes, most_open);
      if (predicted_one_pass_gb >= 0.0)
        mxi::print("  memory, predicted from the boxes: one pass %.2f GB of "
                   "boxes at most, two %.2f GB; the budget %.1f GB\n",
                   predicted_one_pass_gb, predicted_two_pass_gb,
                   args.has("--max-memory")
                       ? args.number("--max-memory", 0.0)
                       : 0.75 * mxi::platform::physical_memory_mb() / 1024.0);
      mxi::print("  memory, by what holds it, each at its largest: boxes open "
                 "%.2f GB (%zu), held for fitting %.2f GB (%zu), held in "
                 "overlap groups %.2f GB (%zu)\n",
                 memory_most.open / 1e9, memory_most.n_open,
                 memory_most.held / 1e9, memory_most.n_held,
                 memory_most.groups / 1e9, memory_most.n_groups);
      mxi::print("  the three together at most %.2f GB -- open %.2f, held "
                 "%.2f, groups %.2f -- of the process's peak %.2f GB; the rest "
                 "the images, the tables, arrays kept for the next boxes and "
                 "what the allocator keeps\n",
                 (memory_together.open + memory_together.held +
                  memory_together.groups) /
                     1e9,
                 memory_together.open / 1e9, memory_together.held / 1e9,
                 memory_together.groups / 1e9, peak_memory_mb() / 1e3);
      {
        const mxi::platform::MemoryNow &m = memory_resident_most;
        std::string said;
        char part[160];
        if (m.heap_in_use >= 0.0) {
          // The rest only where it is one: free blocks need not be resident
          // (macOS gave -1.82 GB on 9uoa), so where they outweigh it the
          // difference measures nothing.
          const double rest = m.resident - m.heap_in_use - m.heap_free;
          if (rest >= 0.0)
            std::snprintf(part, sizeof part,
                          " -- the allocator's blocks in use %.2f GB, held "
                          "free %.2f GB, the rest %.2f GB (device buffers, the "
                          "program, mapped files)",
                          m.heap_in_use / 1e3, m.heap_free / 1e3, rest / 1e3);
          else
            std::snprintf(part, sizeof part,
                          " -- the allocator's blocks in use %.2f GB, held "
                          "free %.2f GB, not all of it resident",
                          m.heap_in_use / 1e3, m.heap_free / 1e3);
          said = part;
        } else if (m.committed >= 0.0) {
          // Committed is not resident: memory committed and never touched is
          // not yet physical, so the difference is no measure of the rest.
          std::snprintf(part, sizeof part,
                        " -- mimalloc has committed %.2f GB, not all of it "
                        "touched",
                        m.committed / 1e3);
          said = part;
        }
        mxi::print("  the process at the sample with the most: %.2f GB "
                   "resident%s\n",
                   m.resident / 1e3, said.c_str());
        if (m.resident < 0.8 * peak_memory_mb())
          mxi::print("  the peak, %.2f GB, came between the samples: a "
                     "moment's copies, as a batch is packed\n",
                     peak_memory_mb() / 1e3);
      }
      mxi::print("  %zu frames read, %zu wanted by a shoebox, each read %.2f "
                 "times; %zu voxels "
                 "on masked pixels, %zu above the trusted range\n",
                 frames_read, wanted.size(),
                 wanted.empty() ? 0.0
                                : static_cast<double>(frames_read) /
                                      static_cast<double>(wanted.size()),
                 bad_pixels, overloaded_pixels);
      {
        // Background and summation, in thread-seconds: the background fit,
        // the rest of integrate_shoebox, and the rest of closing a box; and
        // the fit's iterations.
        double fit = 0.0, shoebox = 0.0, closing = 0.0;
        std::vector<std::int32_t> iterations;
        for (std::size_t r = 0; r < planned.size(); ++r) {
          if (close_time[r] <= 0.0f)
            continue;
          fit += fit_time[r];
          shoebox += shoebox_time[r];
          closing += close_time[r];
          iterations.push_back(fit_iterations[r]);
        }
        if (!iterations.empty()) {
          std::sort(iterations.begin(), iterations.end());
          const auto at = [&](double q) {
            return iterations[static_cast<std::size_t>(
                q * static_cast<double>(iterations.size() - 1))];
          };
          double mean = 0.0;
          for (std::int32_t v : iterations)
            mean += v;
          mean /= static_cast<double>(iterations.size());
          mxi::print("  background and summation, in thread-seconds: the "
                     "background fit %.3f s, the rest of integrate_shoebox "
                     "%.3f s, the rest of closing %.3f s\n",
                     fit, shoebox - fit, closing - shoebox);
          mxi::print("  the background fit's iterations: mean %.1f, median %d, "
                     "90%% %d, 99%% %d, most %d\n",
                     mean, at(0.5), at(0.9), at(0.99), iterations.back());
        }
      }
      mxi::print("  opening shoeboxes: building %.3f s, marking neighbours "
                 "%.3f s, wall\n",
                 t_build, t_mark);
      mxi::print(
          "  reading frames, in thread-seconds: fetching %.3f s (%.2f x wall), "
          "decompressing %.3f s (%.2f x), filling shoeboxes %.3f s (%.2f x)\n",
          t_fetch, per(t_fetch), t_decompress, per(t_decompress), t_fill,
          per(t_fill));
      if (use_gpu) {
        double device[3] = {0.0, 0.0, 0.0};
        fit_device_times(device);
        mxi::print("  profile fitting in single precision, %s: %.3f s on the "
                   "CPU's side -- "
                   "preparing %.3f s (the local references), waiting for a "
                   "free slot %.3f s, packing %.3f s, handing over "
                   "%.3f s, waiting for the device %.3f s",
                   on_device ? fit_device_name() : "emulated on the CPU",
                   t_fit_batched.seconds() + t_gpu_wait.seconds(),
                   t_gpu_prepare.seconds(), t_gpu_slot.seconds(),
                   t_gpu_pack.seconds(), t_gpu_device.seconds(),
                   t_gpu_wait.seconds());
        if (on_device)
          mxi::print(" (on the device: uploading %.3f s, %.2f GB for %zu "
                     "boxes, %.1f GB/s; the "
                     "kernel %.3f s; downloading %.3f s)",
                     device[0], gpu_bytes / 1e9, gpu_boxes,
                     device[0] > 0.0 ? gpu_bytes / 1e9 / device[0] : 0.0,
                     device[1], device[2]);
        mxi::print("\n");
      }
      mxi::print(
          "  profile fitting, in thread-seconds: interpolating the reference "
          "%.3f s, "
          "carrying it onto the pixels %.3f s, the least squares %.3f s\n",
          t_fit_interpolate.seconds(), t_fit_onto.seconds(),
          t_fit_solve.seconds());
      if (single_pass)
        mxi::print("  one pass: at most %zu shoeboxes held for fitting, %.2f "
                   "GB of pixels and "
                   "masks\n",
                   most_held, most_held_bytes / 1e9);
    }
    return 0;
  } catch (const std::exception &error) {
    mxi::eprint("mxi integrate: %s\n", error.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (integrate) -- apps/mxi.cc.
int mxi_integrate_main(int argc, char **argv) {
  // Mirrored to mxi_integrate.log in the working directory, as DIALS writes
  // dials.<program>.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_integrate.log");
  return mxi::run_integrate(argc, argv);
}

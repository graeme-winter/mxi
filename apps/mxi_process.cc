// mxi process: the whole sequence, import to export, a step at a time -- as
// a script of the eight commands would run it, each its own mxi command on
// the file the one before wrote, its own output and log. Options go where
// they belong: -j to every step, --gpu to spot finding and integration,
// --no-joint to indexing, --small-molecule to symmetry,
// --cell and --space-group to indexing (and the group to scaling),
// --d-min-auto and --anomalous to scaling. A step that fails stops it, said by
// name, its exit code and its log, with the command to run it again once put
// right (Graeme, 5 November: "given the simple script I typically use").
//
// Given a .rflx instead of images, it picks up after the step that wrote it
// and finishes: a cluster mxi correlation wrote is scaled and exported, each
// cluster as the tutorial's cows, pigs and people do by hand (Graeme, 5
// November). The file's own writer, its root attribute "creator", says
// which step that was; its summary's last step only where there is none.
//
// Each step is a call, in this process, of the command it is (commands.hh)
// with the arguments it would have been given typed -- not, as it was until 7
// November, a process of its own (Graeme: no process starting another, the
// code the simpler and Windows the nearer; docs/windows.md). Each step's log
// is opened on top of this one's and closed when it returns; every step is
// given -j, so no step's threads are another's. What it costs: a step that
// crashes takes the run with it, without the message below of where it
// stopped; a step that fails, and returns, keeps it.
//
// Nor through files, since 29 December (Graeme: refined.rflx and scaled.rflx
// hold all the unique information of a run that succeeds): those two are
// written, and every other step's output handed to the next in memory
// (rflx::Handover), written only if that step fails -- strong.rflx where
// indexing does -- or with --keep-all. Every row found is a row of
// refined.rflx, every row integrated one of scaled.rflx.

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <set>
#include <string>
#include <vector>

#include "args.hh"
#include "commands.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "rflx.hh"
#include "timing.hh"

namespace {

const char *const kUsage =
    "usage: mxi process MASTER.nxs... [options]\n"
    "       mxi process FILE.rflx [options]\n"
    "  -j, --threads N   threads for everything this does in parallel; 0, "
    "every\n"
    "                    core this job may use (0)\n"
    "The whole sequence, a step at a time: mxi import, find, index, refine,\n"
    "integrate, symmetry, scale and export, each on the file the one before\n"
    "wrote, as a script of them would run them. Stops at a step that fails,\n"
    "saying which, its log, and the command to run it again.\n"
    "Writes refined.rflx, scaled.rflx and scaled.mtz. The other steps' files\n"
    "are handed on in memory, and written only where the next step fails, or\n"
    "where one of that name is there already, from an earlier run.\n"
    "Or given one .rflx, it picks up after the step that wrote it and\n"
    "finishes: a cluster from mxi correlation --write-clusters is scaled and\n"
    "exported; strong.rflx is indexed, and so on.\n"
    "  -j N              to every step\n"
    "  --gpu             spot finding and integration on the GPU\n"
    "  --one-pass        mxi integrate --one-pass: one pass over the images\n"
    "                    however much memory it would hold\n"
    "  --max-memory GB   mxi integrate's budget for one pass, beyond which it\n"
    "                    takes two (three-quarters of the machine's memory)\n"
    "  --cell a,b,c,alpha,beta,gamma   the known cell: mxi index --unit-cell\n"
    "  --metrology FILE  where the detector's modules are: mxi import\n"
    "                    --metrology\n"
    "  --no-joint        several sweeps, each a crystal indexed on its own:\n"
    "                    mxi index --no-joint\n"
    "  --small-molecule  every space group, centrosymmetric too:\n"
    "                    mxi symmetry --small-molecule\n"
    "  --space-group NAME  the known space group: mxi scale --space-group, "
    "and\n"
    "                    with --cell, mxi index --space-group\n"
    "  --d-min-auto      mxi scale --d-min-auto: the limit from CC half\n"
    "  --anomalous       mxi scale --anomalous: Friedel mates apart, for a\n"
    "                    strong anomalous signal\n"
    "  --keep-all        every step's file written: imported, strong, "
    "indexed,\n"
    "                    integrated and symmetrized.rflx too\n"
    "  --dry-run         the commands, printed; nothing run\n"
    "  --timing          to every step that times itself (find to scale),\n"
    "                    and at the end each step's time, import and export\n"
    "                    too\n";

struct Step {
  std::string name;              // the mxi command
  std::vector<std::string> args; // after the command: inputs, then options
  std::string output;            // what it writes
};

std::string shown(const Step &s) {
  std::string out = "mxi " + s.name;
  for (const std::string &a : s.args) {
    const bool plain =
        a.find_first_of(" \t'\"$\\") == std::string::npos && !a.empty();
    out += " " + (plain ? a : "'" + a + "'");
  }
  return out;
}

// Runs a step as `mxi STEP ARGS...` would, in this process: its command
// called with argv as mxi's dispatch gives it, its log closed when it
// returns. Its exit code; 1, said, where it throws what nothing caught, or
// where mxi has no such command.
std::int32_t run(const Step &s) {
  const mxi::Command command = mxi::command_named(s.name.c_str());
  if (command == nullptr) {
    mxi::eprint("mxi process: mxi has no command %s\n", s.name.c_str());
    return 1;
  }
  std::vector<std::string> words = {"mxi " + s.name};
  words.insert(words.end(), s.args.begin(), s.args.end());
  std::vector<char *> argv;
  for (std::string &w : words)
    argv.push_back(w.data());
  argv.push_back(nullptr);
  const std::size_t logs = mxi::log_depth();
  std::int32_t code = 1;
  try {
    code = command(static_cast<int>(words.size()), argv.data());
  } catch (const std::exception &e) {
    mxi::eprint("mxi %s: %s\n", s.name.c_str(), e.what());
  } catch (...) {
    mxi::eprint("mxi %s: stopped by an error of no kind known\n",
                s.name.c_str());
  }
  mxi::flush();
  mxi::close_logs_to(logs);
  return code;
}

// The step after the one that wrote a .rflx: by its writer, "creator"; where
// that says nothing, by its summary's last step. "" where neither tells.
std::string next_after(const std::string &path, std::string *by) {
  static const std::vector<std::pair<std::string, std::string>> next = {
      {"mxi_import", "find"},
      {"mxi_find", "index"},
      {"mxi_index", "refine"},
      {"mxi_refine", "integrate"},
      {"mxi_integrate", "symmetry"},
      {"mxi_symmetry", "scale"},
      {"mxi_scale", "export"},
      // A cluster: a subset of the crystals, to be scaled afresh.
      {"mxi_correlation", "scale"},
      // Untrusted regions set: spot finding on, whatever file was masked
      // (docs/mask.md) -- the regions change which pixels finding and
      // integration may use, so no step before stands (Graeme's masked.rflx,
      // written by mxi untrusted, had been refused).
      {"mxi_untrusted", "find"}};
  const auto find = [&](const std::string &program) -> std::string {
    for (const auto &[from, step] : next)
      if (from == program)
        return step;
    return "";
  };
  const std::string creator = mxi::rflx::read_creator(path);
  if (const std::string step = find(creator); !step.empty()) {
    *by = creator + ", which wrote it";
    return step;
  }
  // Else the summary's steps, last first: the latest one known says what
  // follows -- past a program of no step's own (mxi split, mxi combine).
  if (const auto summary = mxi::rflx::read_summary(path)) {
    const mxi::json::Value &steps = (*summary)["steps"];
    if (steps.is_array())
      for (auto it = steps.as_array().rbegin(); it != steps.as_array().rend();
           ++it) {
        const mxi::json::Value &program = (*it)["program"];
        if (!program.is_string())
          continue;
        if (const std::string step = find(program.as_string()); !step.empty()) {
          *by = program.as_string() +
                ", the last step its summary records with "
                "one to follow";
          return step;
        }
      }
  }
  *by = creator;
  return "";
}

std::string join(const std::vector<std::string> &words) {
  std::string out;
  for (const std::string &w : words)
    out += (out.empty() ? "" : " ") + w;
  return out;
}

std::string ends(const std::string &s, std::size_t n) {
  return s.size() >= n ? s.substr(s.size() - n) : "";
}

} // namespace

// The program's entry, run by mxi (process) -- apps/mxi.cc.
int mxi_process_main(int argc, char **argv) {
  using namespace mxi;
  const std::set<std::string> known = {
      "--gpu",        "--cell",     "--space-group",    "--d-min-auto",
      "--dry-run",    "--no-joint", "--small-molecule", "--help",
      "-h",           "--timing",   "--anomalous",      "--one-pass",
      "--max-memory", "--keep-all", "--metrology"};
  const std::set<std::string> takes_value = {"--cell", "--space-group",
                                             "--max-memory", "--metrology"};
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  if (!args.ok) {
    mxi::eprint("mxi process: %s\n", args.error.c_str());
    mxi::put(mxi::Stream::err, kUsage);
    return 2;
  }
  if (args.has("--help") || args.has("-h")) {
    mxi::put(mxi::Stream::out, kUsage);
    return 0;
  }
  if (args.positional.empty()) {
    mxi::eprint("mxi process: the images' master files, one a sweep\n");
    mxi::put(mxi::Stream::err, kUsage);
    return 2;
  }
  const bool dry = args.has("--dry-run");
  if (!dry && !only_asks_for_help(argc, argv))
    mirror_to_log("mxi_process.log");

  std::vector<std::string> threads;
  if (args.has("-j"))
    threads = {"-j", args.value("-j", "0")};
  const bool gpu = args.has("--gpu");
  const std::string cell = args.value("--cell", "");
  const std::string group = args.value("--space-group", "");

  const auto with = [](std::vector<std::string> a,
                       const std::vector<std::string> &b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
  };
  std::vector<Step> steps;
  steps.push_back({"import", args.positional, "imported.rflx"});
  if (args.has("--metrology"))
    steps.back().args.insert(steps.back().args.end(),
                             {"--metrology", args.value("--metrology", "")});
  steps.push_back({"find", {"imported.rflx"}, "strong.rflx"});
  if (gpu)
    steps.back().args.push_back("--gpu");
  steps.push_back({"index", {"strong.rflx"}, "indexed.rflx"});
  if (!cell.empty()) {
    steps.back().args.insert(steps.back().args.end(), {"--unit-cell", cell});
    if (!group.empty())
      steps.back().args.insert(steps.back().args.end(),
                               {"--space-group", group});
  }
  // Several crystals, a sweep each, indexed apart: as the tutorial's cows,
  // pigs and people, the steps after running as for one.
  if (args.has("--no-joint"))
    steps.back().args.push_back("--no-joint");
  steps.push_back({"refine", {"indexed.rflx"}, "refined.rflx"});
  steps.push_back({"integrate", {"refined.rflx"}, "integrated.rflx"});
  if (gpu)
    steps.back().args.push_back("--gpu");
  // Integration's one pass or two (22 November): its memory budget, and
  // insisting on one, passed on.
  if (args.has("--one-pass"))
    steps.back().args.push_back("--one-pass");
  if (args.has("--max-memory"))
    steps.back().args.insert(steps.back().args.end(),
                             {"--max-memory", args.value("--max-memory", "")});
  steps.push_back({"symmetry", {"integrated.rflx"}, "symmetrized.rflx"});
  if (args.has("--small-molecule"))
    steps.back().args.push_back("--small-molecule");
  steps.push_back({"scale", {"symmetrized.rflx"}, "scaled.rflx"});
  if (!group.empty())
    steps.back().args.insert(steps.back().args.end(), {"--space-group", group});
  if (args.has("--d-min-auto"))
    steps.back().args.push_back("--d-min-auto");
  // Graeme, 15 November: given to mxi process, refused as unknown -- the
  // anomalous data set's run had to be scaled again by hand.
  if (args.has("--anomalous"))
    steps.back().args.push_back("--anomalous");
  steps.push_back({"export", {"scaled.rflx"}, "scaled.mtz"});

  // One .rflx: from the step after the one that wrote it, that file its
  // input; the options of the steps done before said to be unused.
  const bool resuming =
      args.positional.size() == 1 && ends(args.positional[0], 5) == ".rflx";
  if (resuming) {
    const std::string &file = args.positional[0];
    std::string by;
    std::string first;
    try {
      first = next_after(file, &by);
    } catch (const std::exception &e) {
      mxi::eprint("mxi process: %s\n", e.what());
      return 1;
    }
    if (first.empty()) {
      mxi::eprint("mxi process: %s says neither the step that wrote it nor "
                  "one to follow%s: run the next step by hand\n",
                  file.c_str(),
                  by.empty() ? "" : (" (written by " + by + ")").c_str());
      return 1;
    }
    std::size_t k = 0;
    while (steps[k].name != first)
      ++k;
    // Past import, refinement takes the modules as well.
    if (args.has("--metrology") && first != "import") {
      for (std::size_t i = k; i < steps.size(); ++i) {
        if (steps[i].name == "refine")
          steps[i].args.insert(steps[i].args.end(),
                               {"--metrology", args.value("--metrology", "")});
      }
    }
    std::set<std::string> later;
    for (std::size_t i = k; i < steps.size(); ++i)
      for (const std::string &a : steps[i].args)
        later.insert(a);
    // Said by the options as given -- --cell, not the --unit-cell indexing
    // takes -- and --space-group only where scaling, which takes it too, is
    // not done as well.
    std::set<std::string> unused;
    for (std::size_t i = 0; i < k; ++i)
      for (const std::string &a : steps[i].args) {
        if (a.rfind("--", 0) != 0 || later.count(a))
          continue;
        unused.insert(a == "--unit-cell" ? "--cell" : a);
      }
    steps.erase(steps.begin(), steps.begin() + static_cast<std::int64_t>(k));
    steps.front().args.front() = file;
    // To stderr in a dry run, so that its output is the commands alone.
    const mxi::Stream note = dry ? mxi::Stream::err : mxi::Stream::out;
    mxi::print_to(note, "mxi process: %s: after %s -- from mxi %s on\n",
                  file.c_str(), by.c_str(), first.c_str());
    for (const std::string &u : unused)
      mxi::print_to(note,
                    "mxi process: %s not used: its step is done already\n",
                    u.c_str());
  }
  for (Step &s : steps)
    s.args = with(s.args, threads);
  // --timing to every step that times itself: import and export have nothing
  // to say, and refuse it.
  const bool timing = args.has("--timing");
  if (timing)
    for (Step &s : steps)
      if (s.name != "import" && s.name != "export")
        s.args.push_back("--timing");

  if (dry) {
    for (const Step &s : steps)
      mxi::print("%s\n", shown(s).c_str());
    return 0;
  }

  // The options as given, to say again with mxi process.
  std::string shared;
  if (gpu)
    shared += " --gpu";
  if (!cell.empty())
    shared += " --cell " + cell;
  if (!group.empty())
    shared += " --space-group " + group;
  if (args.has("--no-joint"))
    shared += " --no-joint";
  if (args.has("--d-min-auto"))
    shared += " --d-min-auto";
  if (args.has("--anomalous"))
    shared += " --anomalous";
  if (!threads.empty())
    shared += " -j " + threads[1];
  if (timing)
    shared += " --timing";
  const bool keep_all = args.has("--keep-all");
  if (keep_all)
    shared += " --keep-all";
  // Each step's time, for --timing's table at the end -- the steps' own
  // tables say where in each the time went; this, which step took it.
  Timing whole(timing);
  rflx::Handover handover;
  bool left_unwritten = false;
  const std::size_t n = steps.size();
  for (std::size_t i = 0; i < n; ++i) {
    const Step &s = steps[i];
    mxi::print("\n== mxi process: step %zu of %zu: %s\n\n", i + 1, n,
               shown(s).c_str());
    if (ends(s.output, 5) == ".rflx") {
      // On disk: what holds a run, everything if asked, and a file already
      // there, which would else be left beside this run's as if it were its.
      std::error_code unknown;
      const bool to_disk = keep_all || s.output == "refined.rflx" ||
                           s.output == "scaled.rflx" ||
                           std::filesystem::exists(s.output, unknown);
      handover.expect(s.output, to_disk);
      left_unwritten = left_unwritten || !to_disk;
    }
    const double began = Timing::now();
    const std::int32_t code = run(s);
    whole.add("mxi " + s.name, Timing::now() - began);
    if (code != 0) {
      whole.report();
      mxi::print("\n");
      // What it was given, on disk for the commands below.
      try {
        for (const std::string &path : handover.save())
          mxi::print("mxi process: %s written, to go on from\n", path.c_str());
      } catch (const std::exception &e) {
        mxi::eprint("mxi process: what the step was given could not be "
                    "written: %s\n",
                    e.what());
      }
      mxi::eprint("mxi process: stopped at step %zu of %zu, mxi %s, which "
                  "failed (exit %d): its output is above, and in "
                  "mxi_%s.log. Once it is put right, run it again --\n"
                  "  %s\n"
                  "-- and the steps after it, or all that remains:\n"
                  "  mxi process %s%s\n",
                  i + 1, n, s.name.c_str(), code, s.name.c_str(),
                  shown(s).c_str(),
                  s.name == "import" ? join(args.positional).c_str()
                                     : s.args.front().c_str(),
                  shared.c_str());
      return code;
    }
    if (i > 0)
      handover.drop(steps[i - 1].output);
  }
  mxi::print("\nmxi process: all %zu steps done: the scaled data and their "
             "merging statistics in scaled.rflx (mxi show, mxi report), an "
             "unmerged MTZ in scaled.mtz.\n",
             n);
  if (left_unwritten)
    mxi::print("The other steps' files were kept in memory and not written: "
               "--keep-all for them.\n");
  whole.report();
  return 0;
}

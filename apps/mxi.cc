// mxi: every program of the suite as a subcommand of one --
//
//   mxi import ../data/*.nxs
//   mxi find imported.rflx
//   mxi help
//
// One binary, not 24: each carried its own HDF5 and its own copy of the
// library, 156 MB of programs where one is some 8; one file to install; one
// name, which a program of the same name cannot overwrite (Graeme, 28
// October). Each program is its own source still, its main renamed at build
// time to mxi_<name>_main (CMakeLists.txt), and run here with the arguments
// after its name, argv[0] its name as typed -- "mxi find" -- for its messages.
// Called by another name -- mxi_find, a link to this in the build directory,
// for the tests -- the name is the subcommand.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "commands.hh"
#include "completion.hh"
#include "output.hh"
#include "parallel.hh"
#include "platform.hh"

#define MXI_PROGRAM(name) std::int32_t mxi_##name##_main(int argc, char **argv);
MXI_PROGRAM(import)
MXI_PROGRAM(find)
MXI_PROGRAM(index)
MXI_PROGRAM(refine)
MXI_PROGRAM(integrate)
MXI_PROGRAM(symmetry)
MXI_PROGRAM(scale)
MXI_PROGRAM(export)
MXI_PROGRAM(merge)
MXI_PROGRAM(correlation)
MXI_PROGRAM(combine)
MXI_PROGRAM(split)
MXI_PROGRAM(convert)
MXI_PROGRAM(untrusted)
MXI_PROGRAM(show)
MXI_PROGRAM(report)
MXI_PROGRAM(max)
MXI_PROGRAM(profile)
MXI_PROGRAM(foreground)
MXI_PROGRAM(background)
MXI_PROGRAM(forward)
MXI_PROGRAM(grid)
MXI_PROGRAM(residuals)
#if !defined(_WIN32) // POSIX's own reads, timed (docs/windows.md)
MXI_PROGRAM(readtest)
#endif
MXI_PROGRAM(verify)
MXI_PROGRAM(process)
MXI_PROGRAM(triage)
MXI_PROGRAM(search_beam)
MXI_PROGRAM(completion)
#undef MXI_PROGRAM

namespace {

struct Command {
  const char *name;
  std::int32_t (*run)(std::int32_t, char **);
  const char *what;
  bool diagnostic;
  //: What it reads, for the shell to complete (completion.hh): a DIALS pair
  //: or a bare .h5 offered only where there is nothing likelier.
  const char *files;
};

const char *const kMasters = "*.nxs *_master.h5;*.h5";
const char *const kSweeps = "*.rflx *.nxs *_master.h5;*.expt *.h5";
const char *const kProcessed = "*.rflx;*.expt *.refl";
const char *const kRflx = "*.rflx";

const Command kCommands[] = {
    {"import", mxi_import_main, "NXmx files to an experiment list", false,
     kMasters},
    {"find", mxi_find_main, "spots, on the CPU or a GPU", false, kSweeps},
    {"index", mxi_index_main, "a lattice for the spots", false, kProcessed},
    {"refine", mxi_refine_main, "the models against the spots", false,
     kProcessed},
    {"integrate", mxi_integrate_main, "the reflections' intensities", false,
     kProcessed},
    {"symmetry", mxi_symmetry_main, "the Laue group and its setting", false,
     kProcessed},
    {"scale", mxi_scale_main, "scaled and merged intensities", false,
     kProcessed},
    {"export", mxi_export_main, "an unmerged MTZ", false, kProcessed},
    {"merge", mxi_merge_main, "a merged MTZ, with amplitudes", false,
     kProcessed},
    {"process", mxi_process_main, "the steps from import to export, in turn",
     false, kSweeps},
    {"correlation", mxi_correlation_main, "crystals clustered, as cosym", false,
     kProcessed},
    {"triage", mxi_triage_main,
     "twinning and the intensities' statistics, as xtriage", false, kRflx},
    {"search-beam", mxi_search_beam_main,
     "the beam centre from the spots, when indexing fails", false, kProcessed},
    {"combine", mxi_combine_main, "experiment lists joined", false, kRflx},
    {"split", mxi_split_main, "an experiment list taken apart", false, kRflx},
    {"convert", mxi_convert_main, ".rflx to and from .expt and .refl", false,
     "*.rflx *.expt *.refl"},
    {"untrusted", mxi_untrusted_main,
     "the detector's untrusted regions, with no window", false, kRflx},
    {"view", nullptr, "now mxi-view: the images, spots and regions", false,
     nullptr},
    {"ui", nullptr, "now mxi-ui: the interface, its images and its results",
     false, nullptr},
    {"show", mxi_show_main, "what a file holds", false, kProcessed},
    {"report", mxi_report_main, "an HTML report of the processing", false,
     kRflx},
    {"max", mxi_max_main, "the largest count, and whether it fits 16 bits",
     false, kSweeps},
    {"completion", mxi_completion_main,
     "tab completion, for bash or zsh to run", false, nullptr},
    {"verify", mxi_verify_main,
     "how much of what each lattice predicts was seen", true, kProcessed},
    {"profile", mxi_profile_main, "the profile model, estimated", true,
     kProcessed},
    {"foreground", mxi_foreground_main,
     "each reflection's foreground, to see on the images", true, kProcessed},
    {"background", mxi_background_main, "backgrounds fitted to given pixels",
     true, "*"},
    {"forward", mxi_forward_main, "spots rendered onto the pixels", true,
     kProcessed},
    {"grid", mxi_grid_main, "spots in Kabsch space", true, kProcessed},
    {"residuals", mxi_residuals_main, "centroid residuals, decomposed", true,
     kProcessed},
#if !defined(_WIN32)
    {"readtest", mxi_readtest_main, "reading, timed", true, kProcessed},
#endif
};

void list(mxi::Stream out) {
  mxi::print_to(out,
                "mxi %s: processing rotation data, NXmx images to merged "
                "intensities\n\nusage: mxi COMMAND [ARGUMENTS]\n\n",
                MXI_VERSION);
  for (bool diagnostic : {false, true}) {
    mxi::print_to(out,
                  diagnostic ? "\nFor looking at a step:\n" : "Commands:\n");
    for (const Command &c : kCommands)
      if (c.diagnostic == diagnostic)
        mxi::print_to(out, "  %-12s %s\n", c.name, c.what);
  }
  mxi::print_to(out,
                "\nEvery command takes -j N or --threads N: the threads for "
                "everything it\ndoes in parallel; 0, the default, every core "
                "this job may use (on Linux,\nits CPU affinity: a batch "
                "system's allocation, taskset).\n");
  mxi::print_to(out, "\nmxi COMMAND --help for each; mxi --version.\n");
}

// The interface, Python, is commands of its own -- mxi-ui, and mxi-view its
// image viewer, installed with mxi by its wheel (Graeme, 8 November) --
// where mxi had started them for "mxi ui" and "mxi view" (7 November: no
// process starting another, docs/windows.md). Those words, typed, say where
// they went.
std::int32_t moved(const char *command) {
  const char *now = std::strcmp(command, "view") == 0 ? "mxi-view" : "mxi-ui";
  mxi::eprint("mxi %s is a command of its own now: %s, with the same arguments "
              "(pip install mxi, the wheel from the release)\n",
              command, now);
  return 2;
}

// A command's own --help, kept rather than printed, and what it parses.
mxi::CompletionHelp help_of(const std::string &name) {
  mxi::CompletionHelp out;
  const mxi::Command run = mxi::command_named(name.c_str());
  if (run == nullptr)
    return out;
  std::string typed = "mxi " + name, asked = "--help";
  char *args[] = {typed.data(), asked.data(), nullptr};
  const mxi::KeptOutput kept;
  mxi::note_vocabulary(&out.vocabulary);
  run(2, args);
  mxi::note_vocabulary(nullptr);
  out.text = kept.text();
  return out;
}

// mxi __complete WORDS: the shell asking, at a tab, what could come next
// (completion.hh). Not among the commands: nobody types it.
void complete(std::int32_t argc, char **argv) {
  std::vector<mxi::CompletionCommand> commands;
  for (const Command &c : kCommands)
    if (c.run)
      commands.push_back({c.name, c.what, c.files ? c.files : ""});
  const std::string answer = mxi::complete_line(
      std::vector<std::string>(argv + 2, argv + argc), commands, help_of);
  mxi::put(mxi::Stream::out, answer.c_str());
}

} // namespace

namespace mxi {

Command command_named(const char *name) {
  for (const ::Command &c : kCommands)
    if (c.run && std::strcmp(c.name, name) == 0)
      return c.run;
  return nullptr;
}

//: The first line of every program's output and of every log: which mxi,
//: built how, on which machine -- "mxi 1.3.1 (CUDA 12.8, GNU 14.2) on ws448:
//: Linux x86_64, Intel(R) Xeon(R) W-2275 CPU @ 3.30GHz, 28 cores". Logs
//: sent from a dozen machines had said none of it, and each time it had to be
//: asked or worked out (Graeme, 13 November).
std::string banner() {
  std::string out = "mxi " MXI_VERSION " (" MXI_BUILD_DESCRIPTION ")";
  const std::string host = platform::host_name();
  if (!host.empty())
    out += " on " + host;
  out += std::string(": ") + platform::kSystem + " " + platform::kArchitecture;
  const std::string cpu = platform::cpu_name();
  if (!cpu.empty())
    out += ", " + cpu;
  const std::size_t cores = available_cores();
  out += ", " + std::to_string(cores) + (cores == 1 ? " core" : " cores");
  return out;
}

//: The banner set, for the first log the command opens to show and every log
//: to begin with (open_log) -- unless the command was asked only for its
//: help, which is then all it prints, or for mxi process's --dry-run, whose
//: lines are commands to be run as they stand.
void announce(std::int32_t argc, char **argv, std::int32_t first) {
  for (std::int32_t i = first; i < argc; ++i)
    if (std::strcmp(argv[i], "--help") == 0 ||
        std::strcmp(argv[i], "-h") == 0 ||
        std::strcmp(argv[i], "--dry-run") == 0)
      return;
  set_banner(banner() + "\n\n");
}

} // namespace mxi

int main(int argc, char **argv) {
  mxi::platform::prepare_terminal(); // UTF-8 out, on Windows
  // Called as mxi_find (a link): that is the command, argv as given.
  const char *base = std::strrchr(argv[0], '/');
  base = base ? base + 1 : argv[0];
  if (std::strncmp(base, "mxi_", 4) == 0) {
    // A command with a hyphen in its name is linked with an underscore:
    // mxi_search_beam for search-beam.
    std::string linked = base + 4;
    std::replace(linked.begin(), linked.end(), '_', '-');
    for (const Command &c : kCommands)
      if (c.run && linked == c.name) {
        mxi::announce(argc, argv, 1);
        return c.run(argc, argv);
      }
  }
  if (argc < 2 || std::strcmp(argv[1], "help") == 0 ||
      std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0) {
    list(mxi::Stream::out);
    return 0;
  }
  if (std::strcmp(argv[1], "--version") == 0) {
    mxi::print("mxi %s\n", MXI_VERSION);
    return 0;
  }
  if (std::strcmp(argv[1], "__complete") == 0) {
    complete(argc, argv);
    return 0;
  }
  for (const Command &c : kCommands) {
    if (std::strcmp(argv[1], c.name) != 0)
      continue;
    if (!c.run)
      return moved(c.name);
    // argv[0] the command as typed, for its messages: "mxi find".
    std::string typed = std::string("mxi ") + c.name;
    std::vector<char *> args(argv + 1, argv + argc);
    args[0] = typed.data();
    args.push_back(nullptr);
    mxi::announce(argc, argv, 2);
    return c.run(argc - 1, args.data());
  }
  mxi::eprint("mxi: no command '%s'\n\n", argv[1]);
  list(mxi::Stream::err);
  return 2;
}

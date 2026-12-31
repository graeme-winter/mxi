// What could come next on a command line, for the shell to complete.

#include <algorithm>
#include <string>
#include <vector>

#include "../src/completion.hh"
#include "check.hh"

namespace mxi {

namespace {

// A help with each way the commands' own have of heading a line.
CompletionHelp a_help() {
  CompletionHelp out;
  out.text =
      "usage: mxi step [options] FILE.rflx [--bins N]\n"
      "  -j, --threads N   threads for everything\n"
      "  Prose at the margin, naming --scale-p1, another command's,\n"
      "  and --old, a name kept for scripts.\n"
      "  -o, --output PATH          the MTZ (merged.mtz); with --each, the\n"
      "                             stem of each crystal's\n"
      "  --d-min D, --d-max D\n"
      "                    the range compared: all of it\n"
      "  --sigma-b B --sigma-m M   profile model\n"
      "  --depth N samples through the sensor (default: from the thickness)\n"
      "  --shape dials|box  which pixels\n"
      "  --rounds N (4; 0 for none)\n"
      "  --scan-varying [N]  control points\n"
      "  --all             every reflection\n"
      "                    --d-min-auto is another\n";
  out.vocabulary.known = {
      "-o",        "--output", "--each",  "--d-min",        "--d-max",
      "--sigma-b", "--bins",   "--depth", "--scan-varying", "--all",
      "--sigma-m", "--old",    "--shape", "--rounds"};
  out.vocabulary.takes_value = {"-o",        "--output", "--d-min",   "--d-max",
                                "--sigma-b", "--bins",   "--sigma-m", "--depth",
                                "--shape",   "--rounds"};
  out.vocabulary.optional_value = {"--scan-varying"};
  return out;
}

const std::vector<CompletionCommand> kSteps = {
    {"step", "a step", "*.rflx;*.expt *.refl"},
    {"symmetry", "the Laue group", "*.rflx"}};

std::string at(const std::vector<std::string> &words) {
  return complete_line(words, kSteps,
                       [](const std::string &) { return a_help(); });
}

CompletionOption option(const std::string &flag) {
  for (const CompletionOption &o : completion_options(a_help()))
    if (o.flag == flag)
      return o;
  check::fail(flag + " is not among the options");
  return {};
}

void is(const std::string &a, const std::string &b) {
  check::is_true(a == b, "'" + a + "' where '" + b + "' was wanted");
}

} // namespace

TEST(completion_reads_a_commands_options_from_its_help) {
  is(option("--output").value, "PATH");
  is(option("-o").value, "PATH");
  is(option("-o").what, "the MTZ (merged.mtz)");
  is(option("--d-min").value, "D");
  is(option("--d-max").what, "the range compared");
  is(option("--sigma-b").value, "B");
  is(option("--sigma-m").value, "M");
  // One space, where two part most values from their descriptions.
  is(option("--depth").value, "N");
  is(option("--depth").what, "samples through the sensor");
  is(option("--rounds").what, "(4)");
  is(option("--scan-varying").value, "N");
  is(option("--all").value, "");
  is(option("--threads").value, "N");
}

TEST(completion_offers_what_a_command_takes_and_says_it_takes) {
  is(option("--bins").what, ""); // in its usage alone
  is(option("--help").what, "what it does and its options");
  for (const CompletionOption &o : completion_options(a_help())) {
    check::is_true(o.flag != "--old", "taken, and only spoken of");
    check::is_true(o.flag != "--scale-p1", "in the help, and not taken");
    check::is_true(o.flag != "--d-min-auto", "in the help, and not taken");
  }
}

TEST(completion_goes_from_the_command_to_its_files) {
  check::is_true(at({"sym"}).find("word\tsymmetry\tthe Laue group\n") !=
                     std::string::npos,
                 "the commands");
  is(at({"step", ""}), "files\t*.rflx\nfiles\t*.expt *.refl\n");
  is(at({"step", "--all", "in"}), "files\t*.rflx\nfiles\t*.expt *.refl\n");
  is(at({"nothing", ""}), "");
  is(at({}), "");
}

TEST(completion_of_a_value_is_of_what_the_option_wants) {
  is(at({"step", "-o", ""}), "files\t*\n");
  is(at({"step", "--shape", ""}), "word\tdials\t\nword\tbox\t\n");
  is(at({"step", "--d-min", ""}), "note\tD: the range compared\n");
  is(at({"step", "-j", ""}), "note\tN: threads for everything\n");
  // Past its value, the files again; and a value that looks like an option.
  is(at({"step", "--d-min", "2", ""}), "files\t*.rflx\nfiles\t*.expt *.refl\n");
  is(at({"step", "-o", "--d-min", ""}),
     "files\t*.rflx\nfiles\t*.expt *.refl\n");
  // A value that may be left out does not stand in a file's way.
  is(at({"step", "--scan-varying", ""}),
     "files\t*.rflx\nfiles\t*.expt *.refl\n");
}

TEST(completion_has_a_script_for_bash_and_zsh) {
  for (const char *shell : {"bash", "zsh"}) {
    const char *script = completion_script(shell);
    check::is_true(script != nullptr, shell);
    check::is_true(std::string(script).find("__complete") != std::string::npos,
                   "asking mxi");
  }
  check::is_true(completion_script("fish") == nullptr, "and no other");
}

} // namespace mxi

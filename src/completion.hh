#pragma once

// Tab completion in the shell: what could come next on a command line.
//
// The shell's side is a script, `mxi completion zsh` or bash, which knows
// nothing of mxi's commands: at each tab it runs `mxi __complete` with the
// words typed so far, and offers what that answers. So one line in ~/.zshrc
// stays right whatever mxi is installed, and for a build beside it.
//
// The options are each command's own: which it takes, and which of those want
// a value, from what it gives parse_arguments (Vocabulary, args.hh); what each
// is for, from its --help. Nothing here lists them, so an option added to a
// command and its help is completed. What a list is kept of: the files each
// command reads (apps/mxi.cc), and the options whose value is a file
// (completion.cc).

#include <functional>
#include <string>
#include <vector>

#include "args.hh"

namespace mxi {

//: An option as a command's help describes it: "--d-min", "D", "resolution
//: limit". No value: a flag alone.
struct CompletionOption {
  std::string flag;
  std::string value;
  std::string what;
};

//: A command, for completing its name and its files. `files`: the names of
//: what it reads, as the shell's patterns, separated by spaces; and after a
//: ';' those to offer where there is none of the first.
struct CompletionCommand {
  std::string name;
  std::string what;
  std::string files;
};

//: What a command says of its options: its help, and what it parses.
struct CompletionHelp {
  std::string text;
  Vocabulary vocabulary;
};

//: The options `help` describes, in its order: those heading a line of it,
//: as "  -o, --output PATH   where to write"; then those only its usage
//: names, with no description; -j, --threads and --help, which every
//: command takes, if it says nothing of them. An option it takes and has
//: no line for -- an old name, kept for old scripts -- is left out.
std::vector<CompletionOption> completion_options(const CompletionHelp &help);

//: What could come at the last of `words`, the command line after "mxi" as
//: far as the cursor, the last perhaps empty. A line an answer, its fields
//: separated by tabs, for the shell to take those that begin as typed:
//:
//:   word   TEXT WHAT      a command, an option, or one of a value's choices
//:   files  PATTERN ...    files of these names, or else the next line's
//:   note   TEXT           nothing to offer: what is wanted
std::string
complete_line(const std::vector<std::string> &words,
              const std::vector<CompletionCommand> &commands,
              const std::function<CompletionHelp(const std::string &)> &help);

//: The script for a shell, "bash" or "zsh"; nullptr for any other.
const char *completion_script(const std::string &shell);

} // namespace mxi

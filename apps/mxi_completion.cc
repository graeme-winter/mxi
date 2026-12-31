// mxi completion: the shell's side of tab completion, to be evaluated by the
// shell as it starts. What it asks at each tab, mxi __complete, is answered in
// apps/mxi.cc, which has the commands.

#include <cstdint>
#include <string>

#include "args.hh"
#include "completion.hh"
#include "output.hh"

namespace {

const char *const kUsage =
    "usage: mxi completion bash|zsh\n"
    "\n"
    "Tab completion for a shell, printed as a script for it to run: of the\n"
    "commands, each one's options, and the files it reads -- mxi sym<TAB> is\n"
    "mxi symmetry, and <TAB> again lists the .rflx files here. In ~/.zshrc,\n"
    "on macOS most likely:\n"
    "\n"
    "    eval \"$(mxi completion zsh)\"\n"
    "\n"
    "or in ~/.bashrc:\n"
    "\n"
    "    eval \"$(mxi completion bash)\"\n"
    "\n"
    "with mxi on the PATH by then. A new shell has it; a new mxi needs\n"
    "nothing done, the script asking mxi itself at each tab.\n";

} // namespace

// The program's entry, run by mxi (completion) -- apps/mxi.cc.
int mxi_completion_main(int argc, char **argv) {
  const mxi::Arguments args = mxi::parse_arguments(argc, argv, {"--help"}, {});
  if (args.help) {
    mxi::put(mxi::Stream::out, kUsage);
    return 0;
  }
  const char *script = args.ok && args.positional.size() == 1
                           ? mxi::completion_script(args.positional[0])
                           : nullptr;
  if (script == nullptr) {
    mxi::eprint("mxi completion: %s\n%s",
                args.ok ? "for which shell, bash or zsh?" : args.error.c_str(),
                kUsage);
    return 2;
  }
  mxi::put(mxi::Stream::out, script);
  return 0;
}

#include "completion.hh"

#include <algorithm>
#include <cstddef>
#include <set>
#include <sstream>

namespace mxi {

namespace {

const char *const kImages = "*.nxs *_master.h5;*.h5";

// The options whose value is a file, and the names it may have: every
// command's together, no option meaning one thing here and another there. The
// rest want a number or a name, which no list of files helps with.
struct FileOption {
  const char *flag;
  const char *files;
};
const FileOption kFileOptions[] = {
    {"-o", "*"},
    {"--output", "*"},
    {"--out", "*"},
    {"--save-profiles", "*"},
    {"--output-expt", "*.expt"},
    {"--output-refl", "*.refl"},
    {"--html", "*.html"},
    {"--json", "*.json"},
    {"--set", "*.json"},
    {"--hot-list", "*.json"},
    {"--images", kImages},
    {"-x", kImages},
    {"--reference", "*.pdb *.cif *.mmcif *.ent"},
};

std::vector<std::string> split(const std::string &text, char at) {
  std::vector<std::string> out;
  std::istringstream in(text);
  for (std::string part; std::getline(in, part, at);)
    if (!part.empty())
      out.push_back(part);
  return out;
}

// The first of a description, for a line of a list: to the end of its first
// clause, and no longer than a list is wide.
std::string in_brief(const std::string &text) {
  std::size_t end = text.size();
  for (const char *stop : {"; ", ": ", ". ", " -- "})
    end = std::min(end, text.find(stop));
  std::string out = text.substr(0, end);
  constexpr std::size_t kWidest = 72;
  const bool cut = out.size() > kWidest;
  if (cut) {
    const std::size_t space = out.rfind(' ', kWidest - 3);
    out.resize(space == out.npos ? kWidest - 3 : space);
  }
  // Not ending within a bracket: "resolution limit (default".
  const std::size_t open = out.rfind('(');
  const bool within =
      open != out.npos && open > 0 && out.find(')', open) == out.npos;
  if (within)
    out.resize(open);
  else if (open == 0 && out.find(')') == out.npos)
    out += ")"; // all of it in one: "(4; 0 disables rejection)"
  while (!out.empty() && std::string(" :;.,").find(out.back()) != out.npos)
    out.pop_back();
  return cut && !within ? out + "..." : out;
}

// `flag` in `text` as a word of its own: not the --d-min of --d-min-auto.
bool names(const std::string &text, const std::string &flag) {
  const auto part_of_one = [](char c) {
    return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-';
  };
  for (std::size_t at = text.find(flag); at != text.npos;
       at = text.find(flag, at + 1)) {
    const std::size_t after = at + flag.size();
    if ((at == 0 || !part_of_one(text[at - 1])) &&
        (after == text.size() || !part_of_one(text[after])))
      return true;
  }
  return false;
}

std::string word(const std::string &text, const std::string &what) {
  return "word\t" + text + "\t" + what + "\n";
}

std::string files(const std::string &groups) {
  std::string out;
  for (const std::string &group : split(groups, ';'))
    out += "files\t" + group + "\n";
  return out;
}

} // namespace

std::vector<CompletionOption> completion_options(const CompletionHelp &help) {
  // Those parse_arguments takes for every command, listed or not.
  std::set<std::string> known = help.vocabulary.known;
  known.insert({"-j", "--threads", "-h", "--help", "--version"});
  std::set<std::string> valued = help.vocabulary.takes_value;
  valued.insert({"-j", "--threads"});
  valued.insert(help.vocabulary.optional_value.begin(),
                help.vocabulary.optional_value.end());

  std::vector<CompletionOption> out;
  std::set<std::string> seen;
  const auto add = [&](const CompletionOption &option) {
    if (seen.insert(option.flag).second)
      out.push_back(option);
  };

  std::vector<std::string> lines;
  std::istringstream in(help.text);
  for (std::string line; std::getline(in, line);)
    lines.push_back(line);
  // Options head a line at the margin, their descriptions well in from it.
  constexpr std::size_t kMargin = 4;
  for (std::size_t i = 0; i < lines.size(); ++i) {
    const std::string &line = lines[i];
    std::size_t at = line.find_first_not_of(' ');
    if (at == line.npos || at == 0 || at > kMargin || line[at] != '-')
      continue;
    // The heading, a word at a time: "-o, --output PATH", "--sigma-b B
    // --sigma-m M". What the command parses says whether a flag has a value,
    // and so where the description begins, whatever the spacing.
    std::vector<CompletionOption> heading;
    std::size_t unvalued = 0; // the first that still wants its value
    while (at != line.npos) {
      const std::size_t end = std::min(line.find(' ', at), line.size());
      std::string token = line.substr(at, end - at);
      if (token.back() == ',')
        token.pop_back();
      const bool wanted = !heading.empty() &&
                          valued.count(heading.back().flag) > 0 &&
                          heading.back().value.empty();
      if (known.count(token) > 0) {
        heading.push_back({token, "", ""});
      } else if (wanted && token[0] != '-') {
        if (token.front() == '[' && token.back() == ']')
          token = token.substr(1, token.size() - 2);
        for (; unvalued < heading.size(); ++unvalued)
          if (valued.count(heading[unvalued].flag) > 0)
            heading[unvalued].value = token;
      } else {
        break;
      }
      at = line.find_first_not_of(' ', end);
    }
    std::string what = at == line.npos ? "" : line.substr(at);
    for (std::size_t k = i + 1; k < lines.size(); ++k) {
      const std::size_t from = lines[k].find_first_not_of(' ');
      if (from == lines[k].npos || from <= kMargin)
        break;
      what += (what.empty() ? "" : " ") + lines[k].substr(from);
    }
    for (CompletionOption &option : heading) {
      option.what = in_brief(what);
      add(option);
    }
  }
  // Those its usage alone names, the usage going on in lines well indented.
  std::string usage;
  for (const std::string &line : lines)
    if (line.rfind("usage:", 0) == 0 ||
        (!usage.empty() && line.rfind("       ", 0) == 0))
      usage += line + "\n";
    else if (!usage.empty())
      break;
  for (const std::string &flag : known)
    if (names(usage, flag))
      add({flag, "", ""});
  add({"-j", "N", "threads for everything this does in parallel"});
  add({"--threads", "N", "threads for everything this does in parallel"});
  add({"--help", "", "what it does and its options"});
  return out;
}

std::string
complete_line(const std::vector<std::string> &words,
              const std::vector<CompletionCommand> &commands,
              const std::function<CompletionHelp(const std::string &)> &help) {
  std::string out;
  if (words.empty())
    return out;
  const std::string &typed = words.back();
  if (words.size() == 1) {
    if (typed.rfind('-', 0) == 0)
      return word("--help", "the commands") +
             word("--version", "mxi's version");
    for (const CompletionCommand &c : commands)
      out += word(c.name, c.what);
    return out + word("help", "the commands");
  }
  const auto command = std::find_if(
      commands.begin(), commands.end(),
      [&](const CompletionCommand &c) { return c.name == words[0]; });
  if (command == commands.end())
    return out;
  if (command->name == "completion")
    return typed.rfind('-', 0) == 0 ? word("--help", "how to set it up")
           : words.size() == 2      ? word("bash", "") + word("zsh", "")
                                    : out;

  const CompletionHelp said = help(command->name);
  const std::vector<CompletionOption> options = completion_options(said);
  const auto option = [&](const std::string &flag) {
    return std::find_if(
        options.begin(), options.end(),
        [&](const CompletionOption &o) { return o.flag == flag; });
  };
  // The option whose value is being typed, if one is: found from the start,
  // since a value may look like an option.
  const auto takes_value = [&](const std::string &flag) {
    return flag == "-j" || flag == "--threads" ||
           said.vocabulary.takes_value.count(flag) > 0;
  };
  std::string wanting;
  for (std::size_t i = 1; i + 1 < words.size(); ++i)
    wanting = wanting.empty() && takes_value(words[i]) ? words[i] : "";
  if (!wanting.empty()) {
    for (const FileOption &f : kFileOptions)
      if (wanting == f.flag)
        return files(f.files);
    const auto o = option(wanting);
    if (o == options.end())
      return out;
    // "dials|box|ellipsoid": one of these.
    if (o->value.find('|') != std::string::npos) {
      for (const std::string &choice : split(o->value, '|'))
        out += word(choice, "");
      return out;
    }
    return "note\t" + (o->value.empty() ? wanting : o->value) +
           (o->what.empty() ? "" : ": " + o->what) + "\n";
  }
  if (typed.rfind('-', 0) == 0) {
    for (const CompletionOption &o : options)
      out += word(o.flag, o.what);
    return out;
  }
  return files(command->files);
}

namespace {

// Each script offers what `mxi __complete` answers, the shell itself listing
// the files, since only it knows its quoting. Every pattern tried before
// giving up on one's names: a .rflx is told by what it is, not by its name.

const char kZsh[] = R"zsh(#compdef mxi
# mxi's completion for zsh, from: mxi completion zsh
#
# In ~/.zshrc:   eval "$(mxi completion zsh)"

_mxi() {
  local program=${(Q)words[1]} answer line pattern
  local -a before fields commands options choices expl
  integer i found=1
  program=${program/#\~\//$HOME/}
  for (( i = 2; i < CURRENT; ++i )); do before+=("${(Q)words[i]}"); done
  answer=$("$program" __complete "$before[@]" "${(Q)PREFIX}" 2>/dev/null) ||
    { _files; return }
  for line in "${(@f)answer}"; do
    fields=("${(@ps:\t:)line}")
    case $fields[1] in
      word)
        line="${fields[2]//:/\\:}${fields[3]:+:$fields[3]}"
        if (( CURRENT == 2 )); then commands+=("$line")
        elif [[ $fields[2] == -* ]]; then options+=("$line")
        else choices+=("$line")
        fi ;;
      note) _message -r "$fields[2]"; return 1 ;;
      files)
        _description files expl 'file'
        _path_files "$expl[@]" -g "$fields[2]" && found=0 && break ;;
    esac
  done
  if (( $#commands + $#options + $#choices )); then
    (( $#commands )) && _describe -t commands 'mxi command' commands && found=0
    (( $#options )) && _describe -o -t options 'option' options && found=0
    (( $#choices )) && _describe -t values 'value' choices && found=0
    return found
  fi
  [[ -n $answer ]] || return 1
  _description directories expl 'directory'
  _path_files "$expl[@]" -/ && found=0
  (( found )) && _files && found=0
  return found
}

if [[ $funcstack[1] == _mxi ]]; then
  _mxi "$@" # as a file of $fpath, on its first use
else
  (( $+functions[compdef] )) || { autoload -Uz compinit && compinit -i }
  compdef _mxi mxi
fi
)zsh";

// To run in bash 3.2, macOS's, which has no compopt: names are then quoted
// here, and the space after each word put here, so that a directory has none.
const char kBash[] =
    R"bash(# mxi's completion for bash, from: mxi completion bash
#
# In ~/.bashrc:   eval "$(mxi completion bash)"

# Files of these patterns, or directories for -d, beginning as typed.
_mxi_files() {
  local typed=$1 pattern name
  local -a patterns
  read -r -a patterns <<< "$2"
  for pattern in "${patterns[@]}"; do
    while IFS= read -r name; do
      if [[ $pattern == -d ]]; then
        [[ $_mxi_plain ]] && name=$name/
      elif [[ -d ${name/#\~\//$HOME/} ]]; then
        continue
      fi
      COMPREPLY+=("$name")
    done < <(if [[ $pattern == -d ]]; then compgen -d -- "$typed"
             else compgen -f -X "!$pattern" -- "$typed"; fi)
  done
}

_mxi() {
  local typed=${COMP_WORDS[COMP_CWORD]} program=${COMP_WORDS[0]}
  local answer kind first rest i name files='' _mxi_plain=''
  COMPREPLY=()
  type compopt > /dev/null 2>&1 || _mxi_plain=yes
  answer=$("${program/#\~\//$HOME/}" __complete \
    "${COMP_WORDS[@]:1:COMP_CWORD-1}" "$typed" 2>/dev/null) || answer=$'files\t*'
  # The name as it is, not as it was quoted.
  name=${typed#[\"\']}
  [[ $name == "$typed" ]] && name=${name//\\/}
  while IFS=$'\t' read -r kind first rest; do
    case $kind in
      word) [[ $first == "$typed"* ]] && COMPREPLY+=("$first") ;;
      files)
        files=yes
        (( ${#COMPREPLY[@]} )) || _mxi_files "$name" "$first" ;;
    esac
  done <<< "$answer"
  if [[ $files ]]; then
    _mxi_files "$name" -d
    (( ${#COMPREPLY[@]} )) || _mxi_files "$name" '*'
  fi
  if [[ ! $_mxi_plain ]]; then
    [[ $files ]] && compopt -o filenames
    return 0
  fi
  for (( i = 0; i < ${#COMPREPLY[@]}; ++i )); do
    name=${COMPREPLY[i]}
    if [[ $typed == [\"\']* ]]; then
      continue # readline closes the quote
    elif [[ $files ]]; then
      printf -v name %q "$name"
      name=${name/#\\\~/\~}
    fi
    [[ $name == */ ]] || name="$name "
    COMPREPLY[i]=$name
  done
}

if type compopt > /dev/null 2>&1; then
  complete -F _mxi mxi
else
  complete -o nospace -F _mxi mxi
fi
)bash";

} // namespace

const char *completion_script(const std::string &shell) {
  return shell == "zsh" ? kZsh : shell == "bash" ? kBash : nullptr;
}

} // namespace mxi

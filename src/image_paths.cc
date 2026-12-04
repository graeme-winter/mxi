// Where an experiment list's image sets point (image_paths.hh).

#include "image_paths.hh"

#include <algorithm>
#include <cctype>
#include <filesystem>

namespace mxi {

namespace {

namespace fs = std::filesystem;

// The keys of an image set naming files, as dxtbx's imageset serialiser
// writes them: one name each, or for "images" (an ImageSet of stills) a list.
const char *const kNamed[] = {"template", "mask", "gain",
                              "pedestal", "dx",   "dy"};
const char *const kListed = "images";

// Whether a name is one to resolve: a non-empty string, not a URL, and not
// absolute. A name with a root but no drive ("/data/x" on Windows) counts as
// absolute: joining it to a directory would only lose the drive dxtbx gives
// it.
bool relative(const json::Value &v) {
  if (!v.is_string() || v.as_string().empty() || is_url(v.as_string()))
    return false;
  const fs::path p(v.as_string());
  return !p.is_absolute() && !p.has_root_directory();
}

std::string joined(const fs::path &directory, const std::string &name) {
  return (directory / fs::path(name)).lexically_normal().string();
}

// `name`, absolute, relative to `directory`: forward slashes, so the file
// reads the same on any system; absolute where nothing relative reaches it.
std::string relative_to(const fs::path &directory, const std::string &name) {
  const fs::path p(name);
  if (!p.is_absolute())
    return name;
  const fs::path r = p.lexically_normal().lexically_relative(directory);
  if (r.empty())
    return name;
  return r.generic_string();
}

fs::path directory_of(const std::string &file) {
  return fs::absolute(fs::path(file)).lexically_normal().parent_path();
}

} // namespace

bool is_url(const std::string &name) {
  const std::size_t colon = name.find("://");
  if (colon == std::string::npos || colon < 2)
    return false;
  if (!std::isalpha(static_cast<unsigned char>(name[0])))
    return false;
  return std::all_of(name.begin(), name.begin() + static_cast<long>(colon),
                     [](char c) {
                       const auto u = static_cast<unsigned char>(c);
                       return std::isalnum(u) || c == '+' || c == '-' ||
                              c == '.';
                     });
}

void resolve_image_paths(json::Value &document, const std::string &file) {
  if (!document.is_object() || !document.contains("imageset"))
    return;
  json::Value &sets = document.as_object()["imageset"];
  if (!sets.is_array())
    return;
  const fs::path directory = directory_of(file);
  for (json::Value &set : sets.as_array()) {
    if (!set.is_object())
      continue;
    json::Object &o = set.as_object();
    json::Array noted;
    for (const char *key : kNamed) {
      const auto at = o.find(key);
      if (at == o.end() || !relative(at->second))
        continue;
      at->second = json::Value(joined(directory, at->second.as_string()));
      noted.push_back(json::Value(key));
    }
    const auto images = o.find(kListed);
    if (images != o.end() && images->second.is_array()) {
      bool any = false;
      for (json::Value &name : images->second.as_array())
        if (relative(name)) {
          name = json::Value(joined(directory, name.as_string()));
          any = true;
        }
      if (any)
        noted.push_back(json::Value(kListed));
    }
    // The note is this file's alone: a note a file somehow carried is not.
    if (noted.empty())
      o.erase(kRelativeKey);
    else
      o[kRelativeKey] = json::Value(std::move(noted));
  }
}

json::Value for_writing(const json::Value &document, const std::string &file) {
  if (!document.is_object() || !document["imageset"].is_array())
    return document;
  json::Value out = document;
  bool directory_known = false;
  fs::path directory;
  for (json::Value &set : out.as_object()["imageset"].as_array()) {
    if (!set.is_object())
      continue;
    json::Object &o = set.as_object();
    const auto note = o.find(kRelativeKey);
    if (note == o.end())
      continue;
    if (!directory_known) {
      directory = directory_of(file);
      directory_known = true;
    }
    if (note->second.is_array())
      for (const json::Value &key : note->second.as_array()) {
        if (!key.is_string())
          continue;
        const auto at = o.find(key.as_string());
        if (at == o.end())
          continue;
        if (at->second.is_string() && !is_url(at->second.as_string()))
          at->second =
              json::Value(relative_to(directory, at->second.as_string()));
        else if (at->second.is_array())
          for (json::Value &name : at->second.as_array())
            if (name.is_string() && !is_url(name.as_string()))
              name = json::Value(relative_to(directory, name.as_string()));
      }
    o.erase(kRelativeKey);
  }
  return out;
}

} // namespace mxi

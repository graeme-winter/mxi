// An image set's relative names, read against the file's directory and
// written relative to the new file's, as dxtbx does (src/image_paths.hh,
// graeme-winter/mxi#5).

#include <filesystem>
#include <string>

#include "../src/expt.hh"
#include "../src/image_paths.hh"
#include "../src/json.hh"
#include "../src/rflx.hh"
#include "check.hh"

namespace mxi {

namespace {

namespace fs = std::filesystem;

// A tree of directories of the test's own, in the system's temporary
// directory: data/ with the images, A/ and B/ for the processing, as the
// issue lays them out.
fs::path fresh_tree(const char *name) {
  const fs::path root =
      fs::path(check::scratch_path(std::string("image_paths_") + name));
  fs::remove_all(root);
  fs::create_directories(root / "data");
  fs::create_directories(root / "A");
  fs::create_directories(root / "B");
  return fs::absolute(root).lexically_normal();
}

json::Value list_with(const json::Object &imageset) {
  json::Object experiment{{"__id__", json::Value("Experiment")},
                          {"identifier", json::Value("x")},
                          {"imageset", json::Value(0)}};
  return json::Value(json::Object{
      {"__id__", json::Value("ExperimentList")},
      {"experiment", json::Value(json::Array{json::Value(experiment)})},
      {"imageset", json::Value(json::Array{json::Value(imageset)})}});
}

std::string named(const json::Value &document, const char *key) {
  return document["imageset"][0][key].as_string();
}

// The working directory changed for a scope, and put back.
struct InDirectory {
  explicit InDirectory(const fs::path &to) : was(fs::current_path()) {
    fs::current_path(to);
  }
  ~InDirectory() { fs::current_path(was); }
  fs::path was;
};

} // namespace

TEST(a_relative_name_is_the_files_directorys_not_the_working_directorys) {
  const fs::path root = fresh_tree("read");
  json::Value document =
      list_with({{"template", json::Value("../data/x_master.h5")},
                 {"mask", json::Value("mask.pickle")},
                 {"gain", json::Value()},
                 {"images", json::Value(json::Array{json::Value("s_1.cbf"),
                                                    json::Value("/abs/s_2.cbf")})}});
  {
    // From the tree's top, as `mxi find A/imported.expt` would.
    const InDirectory in(root);
    resolve_image_paths(document, "A/imported.expt");
  }
  check::is_true(named(document, "template") ==
                     (root / "data" / "x_master.h5").string(),
                 "the template the data's: " + named(document, "template"));
  check::is_true(named(document, "mask") == (root / "A" / "mask.pickle").string(),
                 "the mask beside the file: " + named(document, "mask"));
  check::is_true(document["imageset"][0]["gain"].is_null(), "null stays null");
  const json::Value &images = document["imageset"][0]["images"];
  check::is_true(images[0].as_string() == (root / "A" / "s_1.cbf").string(),
                 "a still's image beside the file");
  check::is_true(images[1].as_string() == "/abs/s_2.cbf",
                 "an absolute one as it was");
  check::is_true(document["imageset"][0][kRelativeKey].size() == 3,
                 "template, mask and images noted as relative");
}

TEST(absolute_names_and_urls_are_left_as_they_are_and_not_noted) {
  json::Value document = list_with(
      {{"template", json::Value("https://example.org/data/x_master.h5")},
       {"mask", json::Value("/data/mask.pickle")}});
  resolve_image_paths(document, "anywhere/imported.expt");
  check::is_true(named(document, "template") ==
                     "https://example.org/data/x_master.h5",
                 "a URL unchanged");
  check::is_true(named(document, "mask") == "/data/mask.pickle",
                 "an absolute name unchanged");
  check::is_true(!document["imageset"][0].contains(kRelativeKey),
                 "nothing noted");
  check::is_true(json::dump(for_writing(document, "elsewhere/out.expt")) ==
                     json::dump(document),
                 "and written as read");
  check::is_true(is_url("file:///data/x.h5"), "file:// a URL");
  check::is_true(!is_url("C:/data/x.h5") && !is_url("data/x.h5"),
                 "a drive or a directory not");
}

TEST(a_relative_name_is_written_relative_to_the_new_files_directory) {
  const fs::path root = fresh_tree("write");
  json::Value document =
      list_with({{"template", json::Value("../data/x_master.h5")}});
  resolve_image_paths(document, (root / "A" / "imported.expt").string());

  // Beside the input: as it was read.
  const json::Value same =
      for_writing(document, (root / "A" / "found.expt").string());
  check::is_true(named(same, "template") == "../data/x_master.h5",
                 "the same directory, the same name: " +
                     named(same, "template"));
  check::is_true(!same["imageset"][0].contains(kRelativeKey),
                 "the note not written");
  // At the top, as `mxi combine A/... B/... -o combined.rflx` writes.
  const json::Value top =
      for_writing(document, (root / "combined.expt").string());
  check::is_true(named(top, "template") == "data/x_master.h5",
                 "from the top: " + named(top, "template"));
  // Deeper, through a relative name for the output.
  {
    const InDirectory in(root / "B");
    const json::Value deeper = for_writing(document, "sub/dir/out.expt");
    check::is_true(named(deeper, "template") == "../../../data/x_master.h5",
                   "from B/sub/dir: " + named(deeper, "template"));
  }
  // In memory nothing changed.
  check::is_true(named(document, "template") ==
                     (root / "data" / "x_master.h5").string(),
                 "memory still absolute");
}

TEST(an_expt_and_a_rflx_read_from_anywhere_lead_to_the_same_images) {
  const fs::path root = fresh_tree("files");
  const json::Value document =
      list_with({{"__id__", json::Value("ImageSequence")},
                 {"template", json::Value("../data/x_master.h5")}});
  const std::string want = (root / "data" / "x_master.h5").string();
  json::dump_file((root / "A" / "imported.expt").string(), document);
  {
    const InDirectory in(root);
    const json::Value read = read_experiment_document("A/imported.expt");
    check::is_true(named(read, "template") == want,
                   "the .expt from the top: " + named(read, "template"));
    check::is_true(read_experiments("A/imported.expt").image_template == want,
                   "the list's image_template the same");
    // Written to B, as a step's output somewhere else, both ways.
    write_experiment_document("B/out.expt", read);
    rflx::write("B/out.rflx", &read, nullptr, "mxi_tests");
  }
  check::is_true(named(json::parse_file((root / "B" / "out.expt").string()),
                       "template") == "../data/x_master.h5",
                 "the .expt in B, relative to B");
  {
    const InDirectory in(root / "data");
    const std::optional<json::Value> back = rflx::read_experiments("../B/out.rflx");
    check::is_true(back && named(*back, "template") == want,
                   "the .rflx in B, read from data/, the same images");
    const json::Value expt = read_experiment_document("../B/out.expt");
    check::is_true(named(expt, "template") == want,
                   "and the .expt in B: " + named(expt, "template"));
  }
  fs::remove_all(root);
}

} // namespace mxi

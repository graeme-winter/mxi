// Where an experiment list's image sets point, read and written as dxtbx does
// (graeme-winter/mxi#5).
//
// An image set's file names -- the template, a still's images, the mask, gain,
// pedestal and dx, dy maps -- may be relative, and dxtbx resolves a relative
// one against the directory of the file it is in, not the working directory
// (ExperimentListFactory.from_json_file, dxtbx.serialize.filename.
// resolve_path): an .expt saying "../data/x_master.h5" means the same images
// wherever it is read from. mxi had used the string as it stood: run from
// anywhere but the file's directory it opened the wrong path, and every
// program writing an experiment list copied it into an output elsewhere,
// where it no longer led to the images.
//
// So, in memory, every such name is absolute: resolve_image_paths, applied
// where a document is read (read_experiment_document and
// rflx::read_experiments), joins a relative one to the file's directory. And
// on disk each keeps the form it came in: for_writing, applied where a
// document is written, writes one that was relative relative to the new
// file's directory, and an absolute one as it is. Both lexically, as
// os.path.abspath is, never through the file system's links. A URL is left
// alone, as is a name relative paths cannot reach (another drive, on
// Windows), which is written absolute.
//
// Which names were relative is noted in the image set itself, under
// kRelativeKey, a list of its keys; for_writing takes the note out, so no
// file carries it. The note travels with the image set -- mxi combine
// appending each input's, mxi split parting them -- which is the point of
// keeping it there.

#pragma once

#include <string>

#include "json.hh"

namespace mxi {

//: The image set's note of which of its names were relative when read.
inline constexpr const char *kRelativeKey = "__mxi_relative_paths__";

//: Whether `name` is a URL ("https://...", "file:///..."), which no directory
//: changes.
bool is_url(const std::string &name);

//: Every relative name in the document's image sets made absolute against
//: the directory of `file`, the file it was read from, and noted as relative.
//: Absolute names and URLs unchanged; a document with no image sets, or
//: already resolved, unchanged.
void resolve_image_paths(json::Value &document, const std::string &file);

//: The document as it is to be written to `file`: each name noted as
//: relative written relative to `file`'s directory, every other as it is, and
//: the notes taken out.
json::Value for_writing(const json::Value &document, const std::string &file);

} // namespace mxi

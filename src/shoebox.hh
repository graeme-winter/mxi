// Shoeboxes: the pixels DIALS carries in the reflection table itself.
//
// This package said for a long time that it had no pixels, and it was wrong.
// `strong.refl` carries a `Shoebox<>` column -- 13.6 MB of it for insulin, one
// box per strong spot -- which is exactly the data the profile model needs.
// Everything up to here read the table and skipped that column.
//
// The layout was derived from a real dials.find_spots file and checked against
// every one of its 13766 records: the bounding boxes match the table's own
// `bbox` column and the records consume the blob exactly, to the byte.
//
//     int32          panel
//     int32 x 6      bbox as x0, x1, y0, y1, z0, z1
//     uint8          the record's version: 1 or 2
//     float32 x N    data          N = (x1-x0)(y1-y0)(z1-z0)
//     uint8  x N     mask          version 2; version 1, int32 x N
//     float32 x N    background    all zero out of dials.find_spots
//
// The byte after the box was taken for a flag, 2 in every record of that
// file; it is the version. A dials.refine table of Graeme's, four
// small-molecule sweeps, was all version 1 -- the mask four bytes a voxel --
// and read as 2 its records fell three bytes a voxel behind. Both are read, a
// version 1 mask narrowed to a byte (its flags all fit), and mxi writes version
// 2 always.
//
// The bounds are half open, as everywhere else here: a box from 2010 to 2014
// is four pixels wide.

#pragma once

#include <cstdint>
#include <memory>
#include <new>
#include <string>
#include <utility>
#include <vector>

#include "refl.hh"

namespace mxi {

// DIALS' mask codes, as they appear in a shoebox. A strong spot out of
// dials.find_spots carries 0 and 5, which is Valid | Foreground.
namespace shoebox_mask {
constexpr std::uint8_t kValid = 1 << 0;
constexpr std::uint8_t kBackground = 1 << 1;
constexpr std::uint8_t kForeground = 1 << 2;
constexpr std::uint8_t kOverlapped = 1 << 3;
//: mxi's own, not DIALS's: a voxel whose count was above the panel's trusted
//: range (fill_row.hh). Set only beside a cleared kValid, so a box written in
//: DIALS's convention (to_dials_convention, which zeroes an invalid voxel's
//: mask) never carries it -- DIALS's bit 4 is BackgroundUsed.
constexpr std::uint8_t kOverloaded = 1 << 4;
} // namespace shoebox_mask

//: An allocator that leaves what it makes as it found it: a vector of it
//: resized is not cleared, so memory every voxel of which is about to be
//: written is written once. std::vector's value-initialisation was the
//: largest part of building a box: ferritin's 6.2 million boxes, some 160 GB
//: of zeros written for each pass that cleared them -- and integration
//: cleared them twice -- at 45 GB/s on a Ryzen 9950X (Graeme, 13 November).
//: assign(n, value) still sets every element, as does a vector made with a
//: count and a value; only resize(n), and a vector made with a count alone,
//: leave the new elements as they were.
template <typename T> struct Uninitialised : std::allocator<T> {
  template <typename U> struct rebind {
    using other = Uninitialised<U>;
  };
  Uninitialised() = default;
  template <typename U> Uninitialised(const Uninitialised<U> &) noexcept {}
  template <typename U> void construct(U *p) noexcept { ::new (p) U; }
  template <typename U, typename... Args> void construct(U *p, Args &&...args) {
    ::new (p) U(std::forward<Args>(args)...);
  }
};

//: A shoebox's values: floats, not cleared when sized (Uninitialised).
using Voxels = std::vector<float, Uninitialised<float>>;

struct Shoebox {
  std::int32_t panel = 0;
  //: x0, x1, y0, y1, z0, z1, half open.
  std::int32_t bbox[6] = {0, 0, 0, 0, 0, 0};
  std::uint8_t flag = 0;
  Voxels data; // resized, not cleared: written whole by whoever fills it
  std::vector<std::uint8_t> mask;
  std::vector<float> background;

  std::int32_t nx() const { return bbox[1] - bbox[0]; }
  std::int32_t ny() const { return bbox[3] - bbox[2]; }
  std::int32_t nz() const { return bbox[5] - bbox[4]; }
  std::size_t size() const {
    return static_cast<std::size_t>(nx()) * static_cast<std::size_t>(ny()) *
           static_cast<std::size_t>(nz());
  }
  //: Index into `data` for a voxel at (x, y, z) relative to the box corner.
  //: Slowest to fastest is z, y, x, which is the order the bytes are in.
  std::size_t at(std::int32_t x, std::int32_t y, std::int32_t z) const {
    return (static_cast<std::size_t>(z) * static_cast<std::size_t>(ny()) +
            static_cast<std::size_t>(y)) *
               static_cast<std::size_t>(nx()) +
           static_cast<std::size_t>(x);
  }
};

//: One record of an encoded `shoebox` column, its arrays where they lie in the
//: column's bytes: no copy, valid as long as the bytes are. They are not
//: aligned, so they are read by memcpy.
struct ShoeboxRecord {
  std::int32_t panel = 0;
  std::int32_t bbox[6] = {0, 0, 0, 0, 0, 0};
  std::uint8_t flag = 0; //: the record's version, 1 or 2
  std::size_t n = 0;     //: voxels
  const char *data = nullptr;
  const char *mask = nullptr; //: four bytes a voxel in version 1, one in 2
  const char *background = nullptr;
  //: The mask, a byte a voxel, whichever version it is.
  void copy_mask(std::uint8_t *out) const;
};

//: Every record of `rows` of them; throws as decode_shoeboxes does.
std::vector<ShoeboxRecord> shoebox_records(const std::string &bytes,
                                           std::size_t rows);

//: Decode the `shoebox` column of a table read from a file.
//:
//: Throws if the blob does not parse exactly: a layout that consumes all but a
//: few bytes is a layout that is wrong somewhere earlier, and reporting the
//: boxes it managed to read would be worse than refusing.
std::vector<Shoebox> decode_shoeboxes(const Table &table);

//: select_rows, keeping the shoeboxes: the rows given, in the order given, and
//: their shoeboxes decoded, taken and encoded again -- the one column kept as
//: bytes that can be split by row, being one record a row. As several sweeps'
//: strong spots are divided among them, each sweep's profile model wanting its
//: own spots' shoeboxes.
Table select_rows_with_shoeboxes(const Table &table,
                                 const std::vector<std::size_t> &rows);

//: concat_rows, keeping the shoeboxes: every other column joined as
//: concat_rows joins it, and the shoeboxes of every table that has them
//: decoded, in order, and encoded as one column -- several sweeps' integrated
//: tables under --save-shoeboxes. A table with shoeboxes joined to one
//: without is refused, as columns that differ are.
Table concat_rows_with_shoeboxes(const std::vector<Table> &tables);

//: Encode, for tests and for writing a table with shoeboxes built here.
//: Put a shoebox's mask into DIALS' convention: a voxel with no measurement
//: in it is zero, with no region bit.
//:
//: Internally a bad pixel keeps its Foreground or Background bit and loses
//: only Valid, so a profile fit can tell a foreground voxel with nothing in it
//: from one that was never foreground. DIALS' mask calculator sets those bits
//: only on voxels that are already Valid, so the combination never occurs
//: there, and a table carrying it was rejected as an invalid structure. Call
//: this on anything going to a file DIALS will read.
//:
//: What is lost is recoverable: the foreground region is geometry, and can be
//: rebuilt from the bounding box and the profile model.
void to_dials_convention(Shoebox *box);

std::string encode_shoeboxes(const std::vector<Shoebox> &boxes);

} // namespace mxi

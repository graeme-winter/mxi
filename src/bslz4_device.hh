// A bitshuffle+LZ4 chunk decoded on the GPU, a warp a block: the compressed
// chunk goes over PCIe instead of the frame. A sketch under evaluation
// (docs/gpu.md, "The threshold a row at a time on the device"), not yet called
// by mxi find.
//
// A 16M frame is 36 MB at 16 bits and some 2.8 MB compressed. The RTX 4060's
// eight PCIe lanes take 3.2 ms over the frame (docs/outstanding.md item 35),
// which is more than a row-at-a-time threshold should take over it on the
// card. The chunk is a header and a run of blocks, each LZ4 on its own and
// bit-transposed on its own (8 KB of pixels by default), so they decode in
// parallel: the host walks the size prefixes to find each block (index(),
// cheap -- a few thousand reads), and on the device one warp takes one block,
// LZ4 into shared memory and then the bit transpose undone into the frame.
//
// LZ4 is a sequence of literals and back-references, each of which has to be
// parsed in order; the warp parses together, every lane reading the same
// bytes, and copies apart, a byte a lane. A back-reference may overlap what
// it is writing -- offset 1 repeats a byte -- so a match is copied in pieces
// no longer than its offset, each of which reads only bytes already written.
//
// The functions are of one lane each, as dext_walk.hh's are, and compiled for
// the host and the device alike. On the host the lanes' work is done in order
// (HostWarp), which is the same: within a piece no lane reads what another
// writes. decode_emulated() decodes a chunk so on the CPU, which is how
// test_bslz4_device checks this against decompress::image() and bitshuffle
// without a GPU.

#ifndef MXI_BSLZ4_DEVICE_HH
#define MXI_BSLZ4_DEVICE_HH

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef __CUDACC__
#define BSLZ4_HD __host__ __device__
#else
#define BSLZ4_HD
#endif

namespace mxi::bslz4_device {

constexpr std::uint32_t kWarp = 32;
// The largest block a warp decodes in shared memory: bitshuffle's default for
// 16 and 32 bits alike. A chunk with larger blocks is the CPU's.
constexpr std::uint32_t kMaxBlockBytes = 8192;
// The most compressed bytes of one block a warp copies into shared memory to
// parse there. Parsing LZ4 is a chain of dependent reads -- the token says
// where the next is -- and from device memory each waits on a fetch: the
// first Metal decoder, reading so, took 2.63 ms a 16M frame on an M4 Max
// against 7.71 on one CPU thread. A block compressed less than 2 times, rare
// in diffraction (the 16M sweep is 12), is declined, and the frame is the
// CPU's to decode.
constexpr std::uint32_t kStageBytes = 4096;

//: What became of a block.
enum class Status : std::uint32_t { decoded = 0, corrupt = 1, declined = 2 };

// region: the index, on the host

//: Where each block of a chunk starts and how many elements it holds.
struct Index {
  std::uint32_t element = 0;        // bytes a pixel
  std::uint32_t block_elements = 0; // a full block's
  std::vector<std::uint32_t> offset; // of each block's 4-byte size prefix
  std::uint32_t last_elements = 0;  // the last block's, a multiple of 8
  std::uint32_t tail_offset = 0;    // the raw tail: n % 8 elements, as stored
  std::uint32_t tail_bytes = 0;
};

inline std::uint32_t big_endian_32(const std::uint8_t *p) {
  return (std::uint32_t{p[0]} << 24) | (std::uint32_t{p[1]} << 16) |
         (std::uint32_t{p[2]} << 8) | std::uint32_t{p[3]};
}

//: The blocks of a bslz4 chunk of `pixels` elements of `element` bytes, with
//: decompress::image()'s checks on the header. Throws std::runtime_error.
inline Index index(const std::uint8_t *chunk, std::size_t chunk_size,
                   std::uint32_t element, std::size_t pixels) {
  Index ix;
  ix.element = element;
  if (chunk_size < 12)
    throw std::runtime_error("too short for a filter header");
  std::uint64_t size = 0;
  for (std::size_t i = 0; i < 8; ++i)
    size = (size << 8) | chunk[i];
  if (size != pixels * element)
    throw std::runtime_error("filter header says " + std::to_string(size) +
                             " bytes uncompressed, expected " +
                             std::to_string(pixels * element));
  std::uint32_t block = big_endian_32(chunk + 8) / element;
  if (block == 0)
    block = kMaxBlockBytes / element; // bitshuffle's default, 8 KB
  if (block % 8 != 0)
    throw std::runtime_error("bitshuffle block not a multiple of 8 elements");
  ix.block_elements = block;
  std::size_t at = 12;
  std::size_t left = pixels;
  while (left >= 8) {
    const std::size_t elements = left >= block ? block : left / 8 * 8;
    if (at + 4 > chunk_size)
      throw std::runtime_error("bitshuffle data truncated at block " +
                               std::to_string(ix.offset.size()));
    const std::uint32_t compressed = big_endian_32(chunk + at);
    if (compressed > chunk_size - at - 4)
      throw std::runtime_error("bitshuffle block " +
                               std::to_string(ix.offset.size()) +
                               " runs past the end of the chunk");
    ix.offset.push_back(static_cast<std::uint32_t>(at));
    ix.last_elements = static_cast<std::uint32_t>(elements);
    at += 4 + compressed;
    left -= elements;
  }
  ix.tail_offset = static_cast<std::uint32_t>(at);
  ix.tail_bytes = static_cast<std::uint32_t>(left * element);
  if (at + ix.tail_bytes > chunk_size)
    throw std::runtime_error("bitshuffle data truncated in its last pixels");
  return ix;
}

// endregion

// region: one lane's part

//: The host's warp: one lane doing every lane's part, in order.
struct HostWarp {
  template <typename F> BSLZ4_HD void each(std::uint32_t count, F f) const {
    for (std::uint32_t k = 0; k < count; ++k)
      f(k);
  }
  BSLZ4_HD void sync() const {}
};

#ifdef __CUDACC__
//: The device's: a lane's share, k = lane, lane + 32, ...
struct DeviceWarp {
  std::uint32_t lane;
  template <typename F> __device__ void each(std::uint32_t count, F f) const {
    for (std::uint32_t k = lane; k < count; k += kWarp)
      f(k);
  }
  __device__ void sync() const { __syncwarp(); }
};
#endif

//: One LZ4 block, `n` bytes at `src`, into `dst`, which holds `capacity`.
//: Returns the bytes written, or -1 if the block is not LZ4 or does not fit.
//: Every lane parses the same bytes and arrives at the same answer.
template <typename Warp>
BSLZ4_HD inline std::int32_t lz4_block(const std::uint8_t *src, std::uint32_t n,
                                       std::uint8_t *dst,
                                       std::uint32_t capacity, const Warp &w) {
  std::uint32_t ip = 0, op = 0;
  while (ip < n) {
    const std::uint32_t token = src[ip++];
    std::uint32_t literals = token >> 4;
    if (literals == 15) {
      std::uint32_t more;
      do {
        if (ip >= n)
          return -1;
        more = src[ip++];
        literals += more;
      } while (more == 255);
    }
    if (literals > n - ip || literals > capacity - op)
      return -1;
    {
      const std::uint8_t *from = src + ip;
      std::uint8_t *to = dst + op;
      w.each(literals, [&](std::uint32_t k) { to[k] = from[k]; });
    }
    ip += literals;
    op += literals;
    if (ip == n)
      break; // the last sequence is literals only
    if (n - ip < 2)
      return -1;
    const std::uint32_t offset = std::uint32_t{src[ip]} |
                                 (std::uint32_t{src[ip + 1]} << 8);
    ip += 2;
    if (offset == 0 || offset > op)
      return -1;
    std::uint32_t length = (token & 15u) + 4;
    if ((token & 15u) == 15u) {
      std::uint32_t more;
      do {
        if (ip >= n)
          return -1;
        more = src[ip++];
        length += more;
      } while (more == 255);
    }
    if (length > capacity - op)
      return -1;
    // The literals just copied may be what this match reads.
    w.sync();
    // In pieces no longer than the offset, so no lane reads a byte another is
    // writing: each piece reads only what earlier pieces, or earlier
    // sequences, wrote.
    const std::uint32_t piece = offset < kWarp ? offset : kWarp;
    for (std::uint32_t done = 0; done < length; done += piece) {
      const std::uint32_t count =
          length - done < piece ? length - done : piece;
      std::uint8_t *to = dst + op + done;
      const std::uint8_t *from = to - offset;
      w.each(count, [&](std::uint32_t k) { to[k] = from[k]; });
      w.sync();
    }
    op += length;
  }
  w.sync();
  return static_cast<std::int32_t>(op);
}

//: The bit transpose undone for the eight elements at byte column `q` of a
//: block of `elements` elements of `element` bytes: bit j of element e is bit
//: e % 8 of byte e / 8 of the j-th row of elements / 8 bytes, j counting from
//: the element's least significant bit. Written little-endian into `out`.
BSLZ4_HD inline void untranspose8(const std::uint8_t *rows,
                                  std::uint32_t elements,
                                  std::uint32_t element, std::uint32_t q,
                                  std::uint8_t *out) {
  const std::uint32_t stride = elements / 8;
  std::uint32_t value[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  for (std::uint32_t j = 0; j < 8 * element; ++j) {
    const std::uint32_t byte = rows[j * stride + q];
    for (std::uint32_t r = 0; r < 8; ++r)
      value[r] |= ((byte >> r) & 1u) << j;
  }
  for (std::uint32_t r = 0; r < 8; ++r)
    for (std::uint32_t b = 0; b < element; ++b)
      out[(8 * q + r) * element + b] =
          static_cast<std::uint8_t>(value[r] >> (8 * b));
}

//: One block of a chunk: its compressed bytes copied into `stage`
//: (kStageBytes) by the whole warp, LZ4 from there into `scratch`
//: (kMaxBlockBytes), then the transpose undone into the frame. Declined if
//: the compressed block will not fit the stage; corrupt if it does not decode
//: to its size.
template <typename Warp>
BSLZ4_HD inline Status block(const std::uint8_t *chunk,
                             std::uint32_t chunk_size, std::uint32_t offset,
                             std::uint32_t elements, std::uint32_t element,
                             std::uint8_t *stage, std::uint8_t *scratch,
                             std::uint8_t *frame_at, const Warp &w) {
  if (offset + 4 > chunk_size)
    return Status::corrupt;
  const std::uint8_t *p = chunk + offset;
  const std::uint32_t compressed = (std::uint32_t{p[0]} << 24) |
                                   (std::uint32_t{p[1]} << 16) |
                                   (std::uint32_t{p[2]} << 8) |
                                   std::uint32_t{p[3]};
  const std::uint32_t bytes = elements * element;
  if (compressed > chunk_size - offset - 4 || bytes > kMaxBlockBytes)
    return Status::corrupt;
  if (compressed > kStageBytes)
    return Status::declined;
  const std::uint8_t *from = p + 4;
  w.each(compressed, [&](std::uint32_t k) { stage[k] = from[k]; });
  w.sync();
  const std::int32_t got = lz4_block(stage, compressed, scratch, bytes, w);
  if (got != static_cast<std::int32_t>(bytes))
    return Status::corrupt;
  w.each(elements / 8, [&](std::uint32_t q) {
    untranspose8(scratch, elements, element, q, frame_at);
  });
  w.sync();
  return Status::decoded;
}

// endregion

//: The whole chunk on the CPU, block by block as the warps take them: for
//: tests, a model of the kernel and not a fast path. Throws if a block is
//: corrupt; returns how many it declined, whose bytes are left as they were,
//: for the CPU to decode the frame instead, as the device's callers do.
inline std::size_t decode_emulated(const std::uint8_t *chunk,
                                   std::size_t chunk_size,
                                   std::uint32_t element, std::size_t pixels,
                                   std::uint8_t *frame) {
  const Index ix = index(chunk, chunk_size, element, pixels);
  std::vector<std::uint8_t> stage(kStageBytes), scratch(kMaxBlockBytes);
  if (std::size_t{ix.block_elements} * element > kMaxBlockBytes)
    throw std::runtime_error("bitshuffle blocks larger than the device takes");
  std::size_t declined = 0;
  for (std::size_t b = 0; b < ix.offset.size(); ++b) {
    const std::uint32_t elements =
        b + 1 == ix.offset.size() ? ix.last_elements : ix.block_elements;
    std::uint8_t *at = frame + b * ix.block_elements * element;
    const Status status =
        block(chunk, static_cast<std::uint32_t>(chunk_size), ix.offset[b],
              elements, element, stage.data(), scratch.data(), at, HostWarp{});
    if (status == Status::corrupt)
      throw std::runtime_error("bitshuffle block " + std::to_string(b) +
                               " did not decode");
    if (status == Status::declined)
      ++declined;
  }
  std::memcpy(frame + pixels * element - ix.tail_bytes,
              chunk + ix.tail_offset, ix.tail_bytes);
  return declined;
}

} // namespace mxi::bslz4_device

#endif // MXI_BSLZ4_DEVICE_HH

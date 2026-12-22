// The GPU's bitshuffle+LZ4 decoder (bslz4_device.hh), its warps' work done in
// order on the CPU: decompress::image()'s bytes, whatever the block size and
// however the last block and the raw tail fall, and a damaged chunk refused.

#include <bitshuffle.h>

#include <cstdint>
#include <cstring>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "../check.hh"
#include "bslz4_device.hh"
#include "decompress.hh"

namespace {

// Counts as a detector's: mostly small, runs of zeroes, a few bright, so LZ4
// finds both literals and back-references of every length and offset.
template <typename T>
std::vector<T> frame(std::size_t n, std::uint32_t seed) {
  std::mt19937 rng(seed);
  std::poisson_distribution<std::int32_t> background(0.4);
  std::uniform_int_distribution<std::uint32_t> bright(0, 60000);
  std::vector<T> f(n);
  for (std::size_t k = 0; k < n; ++k) {
    f[k] = static_cast<T>(background(rng));
    if (rng() % 97 == 0)
      f[k] = static_cast<T>(bright(rng));
    if (rng() % 1009 == 0)
      f[k] = static_cast<T>(~T(0) - (rng() % 2));
  }
  for (std::size_t k = n / 3; k < n / 3 + n / 10 && k < n; ++k)
    f[k] = 0;
  return f;
}

std::vector<std::uint8_t> chunk(const void *pixels, std::size_t n,
                                std::size_t element, std::size_t block) {
  std::vector<std::uint8_t> out(12 +
                                bshuf_compress_lz4_bound(n, element, block));
  const std::uint64_t bytes = n * element;
  const std::uint32_t block_bytes = static_cast<std::uint32_t>(block * element);
  for (std::int32_t i = 0; i < 8; ++i)
    out[static_cast<std::size_t>(i)] =
        static_cast<std::uint8_t>(bytes >> (56 - 8 * i));
  for (std::int32_t i = 0; i < 4; ++i)
    out[static_cast<std::size_t>(8 + i)] =
        static_cast<std::uint8_t>(block_bytes >> (24 - 8 * i));
  const std::int64_t written =
      bshuf_compress_lz4(pixels, out.data() + 12, n, element, block);
  check::is_true(written > 0, "bshuf_compress_lz4");
  out.resize(12 + static_cast<std::size_t>(written));
  return out;
}

template <typename T> void compare(std::size_t h, std::size_t w,
                                   std::size_t block, std::uint32_t seed) {
  const std::size_t n = h * w;
  const std::vector<T> f = frame<T>(n, seed);
  const std::vector<std::uint8_t> c = chunk(f.data(), n, sizeof(T), block);
  std::vector<std::uint8_t> a(n * sizeof(T)), b(n * sizeof(T), 0xa5);
  mxi::decompress::image(c, "bslz4", 8 * sizeof(T), h, w, a);
  const std::size_t declined = mxi::bslz4_device::decode_emulated(
      c.data(), c.size(), sizeof(T), n, b.data());
  const std::string what = std::to_string(h) + " x " + std::to_string(w) +
                           ", " + std::to_string(8 * sizeof(T)) +
                           "-bit, block " + std::to_string(block);
  check::equal(static_cast<std::int64_t>(declined), 0,
               what + ": no block declined");
  if (a != b)
    check::fail(what + ": the device's bytes differ from image()'s");
  check::is_true(std::memcmp(a.data(), f.data(), a.size()) == 0,
                 what + ": and image() gives the frame back");
}

std::string message(const auto &call) {
  try {
    call();
  } catch (const std::runtime_error &e) {
    return e.what();
  }
  return "";
}

} // namespace

TEST(spots_bslz4_device) {
  std::uint32_t seed = 1;
  // Blocks of 8 elements, a few, a row's, bitshuffle's default (0), and the
  // largest a warp takes; frames whose size leaves a last block cut short and
  // a raw tail of 1 to 7 elements, or none.
  const std::size_t sizes[][2] = {{1, 1},  {1, 7},  {3, 5},    {17, 33},
                                  {64, 96}, {101, 203}, {512, 515}};
  for (const auto &s : sizes) {
    for (std::size_t block : {std::size_t{8}, std::size_t{64},
                              std::size_t{1000}, std::size_t{0}}) {
      compare<std::uint16_t>(s[0], s[1], block, seed++);
      compare<std::uint32_t>(s[0], s[1], block, seed++);
    }
    compare<std::uint16_t>(s[0], s[1], 4096, seed++);
    compare<std::uint32_t>(s[0], s[1], 2048, seed++);
  }
}

TEST(spots_bslz4_device_refusals) {
  const std::size_t h = 40, w = 50, n = h * w;
  const std::vector<std::uint16_t> f = frame<std::uint16_t>(n, 5);
  const std::vector<std::uint8_t> c = chunk(f.data(), n, 2, 64);
  std::vector<std::uint8_t> out(n * 4);

  check::is_true(!message([&] {
                    mxi::bslz4_device::decode_emulated(c.data(), c.size(), 4, n,
                                                      out.data());
                  }).empty(),
                 "the wrong pixel size refused at the header");
  const std::vector<std::uint8_t> cut(c.begin(),
                                      c.begin() + static_cast<std::ptrdiff_t>(
                                                      c.size() / 2));
  check::is_true(!message([&] {
                    mxi::bslz4_device::decode_emulated(cut.data(), cut.size(), 2, n,
                                                      out.data());
                  }).empty(),
                 "a truncated chunk refused");
  // A byte of LZ4 changed: refused, or decoded to something; never past the
  // block. Flip bytes through the first block's body and require that the
  // decoder either throws or writes exactly the frame's bytes.
  for (std::size_t at = 16; at < 16 + 200 && at < c.size(); ++at) {
    std::vector<std::uint8_t> bad = c;
    bad[at] ^= 0x5a;
    std::vector<std::uint8_t> guard(n * 2 + 64, 0xcc);
    message([&] {
      mxi::bslz4_device::decode_emulated(bad.data(), bad.size(), 2, n,
                                         guard.data());
    });
    for (std::size_t k = n * 2; k < guard.size(); ++k)
      if (guard[k] != 0xcc)
        check::fail("a damaged chunk wrote past the frame, byte " +
                    std::to_string(at));
  }
  // Blocks larger than a warp's shared memory are the CPU's.
  const std::vector<std::uint8_t> big = chunk(f.data(), n, 2, 8192);
  check::is_true(!message([&] {
                    mxi::bslz4_device::decode_emulated(big.data(), big.size(), 2, n,
                                                      out.data());
                  }).empty(),
                 "16 KB blocks refused");
}

// A block that compresses less than twice will not fit the stage: declined,
// not corrupt, so the frame goes to the CPU; the blocks around it decode.
TEST(spots_bslz4_device_declined) {
  const std::size_t n = 4096 * 3; // three full 16-bit blocks of 4096
  std::vector<std::uint16_t> f(n, 0);
  std::mt19937 rng(11);
  for (std::size_t k = 4096; k < 8192; ++k)
    f[k] = static_cast<std::uint16_t>(rng()); // noise: incompressible
  const std::vector<std::uint8_t> c = chunk(f.data(), n, 2, 0);
  std::vector<std::uint8_t> out(n * 2, 0xee);
  const std::size_t declined =
      mxi::bslz4_device::decode_emulated(c.data(), c.size(), 2, n, out.data());
  check::equal(static_cast<std::int64_t>(declined), 1, "the noisy block declined");
  check::is_true(std::memcmp(out.data(), f.data(), 4096 * 2) == 0 &&
                     std::memcmp(out.data() + 8192 * 2, f.data() + 8192,
                                 4096 * 2) == 0,
                 "and the blocks either side decoded");
  check::is_true(out[4096 * 2] == 0xee && out[8192 * 2 - 1] == 0xee,
                 "and the declined block's bytes left alone");
}

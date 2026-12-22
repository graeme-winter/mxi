// dext_metal.metal's dext_walk_u16 and bslz4_decode executed on the CPU,
// as written, against dext() and decompress::image(): for checking a change
// to those kernels on a machine without a Mac. metal_stdlib beside this file
// makes the Metal source compile as C++ -- a threadgroup is real threads, its
// barriers std::barrier, a SIMD group's prefix sum done across its threads --
// so a wrong barrier, lane or index shows as a wrong answer here. It cannot
// show what only the GPU does: its compiler, its rounding, its scheduling.
// Slow: a 2068 x 2162 frame takes a minute or two.
//
//   g++ -O2 -std=c++20 -w -isystem tests/spots/metal_on_cpu -Isrc \
//       -Ithird_party/bitshuffle/src -I/usr/include/hdf5/serial \
//       tests/spots/metal_on_cpu/run_metal.cc build/libmxi_dext.a \
//       build/libmxi_decompress.a build/libbitshuffle.a \
//       -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lhdf5 -lpthread -o run_metal
//   ./run_metal [data.h5 /dataset [frames]]
//
// Synthetic frames always (24 through the walk, 72 chunks through the
// decoder); real ones from an NXmx data file if given.
#include <metal_stdlib>
#include <cstdio>
#include <cstring>
#include <random>
#include <memory>
#include <thread>
#include <vector>
namespace msl {
#include "dext_metal.metal"
}
#undef kernel
#undef device
#undef threadgroup
#undef constant
#undef thread
#include <bitshuffle.h>
#include <hdf5.h>
#include "decompress.hh"
#include "dext.hh"

template <typename F>
void run_group(uint threads, F body) {
  std::barrier<> group(threads);
  const uint simds = (threads + 31) / 32;
  std::vector<std::unique_ptr<std::barrier<>>> simd;
  for (uint s = 0; s < simds; ++s) simd.push_back(std::make_unique<std::barrier<>>(32));
  std::vector<uint> slots(simds * 32);
  std::vector<std::thread> pool;
  for (uint t = 0; t < threads; ++t)
    pool.emplace_back([&, t] {
      auto &h = metal_exec::here;
      h.group = &group;
      h.simd = simd[t / 32].get();
      h.exchange = &slots[(t / 32) * 32];
      h.lane = t % 32;
      h.width = 32;
      body(t);
    });
  for (auto &p : pool) p.join();
}

std::vector<SignalPixel> walk(const std::vector<uint16_t> &f, int h, int w) {
  std::vector<msl::SignalPixel> out(f.size() + 16);
  metal::atomic_uint counter{};
  const uint capacity = static_cast<uint>(out.size());
  const int gx = (w + 107) / 108, gy = (h + 127) / 128;
  for (int by = 0; by < gy; ++by)
    for (int bx = 0; bx < gx; ++bx)
      run_group(128, [&](uint t) {
        msl::dext_walk_u16(f.data(), out.data(), &counter, capacity, h, w,
                           uint2{uint(bx), uint(by)}, uint2{t, 0}, t % 32);
      });
  const uint n = counter.v.load();
  if (n > capacity) { std::printf("overflow: %u > %u on %d x %d\n", n, capacity, h, w); std::exit(1); }
  std::vector<SignalPixel> r(n);
  std::memcpy(r.data(), out.data(), n * sizeof(SignalPixel));
  std::sort(r.begin(), r.end(), [](auto &a, auto &b) { return a.index < b.index; });
  return r;
}

bool same(const std::vector<SignalPixel> &a, const std::vector<SignalPixel> &b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(SignalPixel)) == 0;
}

std::vector<uint8_t> decode(const std::vector<uint8_t> &c, uint element, size_t pixels) {
  // The host's part, as bslz4_metal.cc: the index, then the kernel.
  std::vector<uint32_t> offsets;
  uint64_t size = 0; for (int i = 0; i < 8; ++i) size = (size << 8) | c[i];
  uint32_t block = ((uint32_t(c[8]) << 24) | (uint32_t(c[9]) << 16) | (uint32_t(c[10]) << 8) | c[11]) / element;
  if (block == 0) block = 8192 / element;
  size_t at = 12, left = pixels; uint32_t last = 0;
  while (left >= 8) {
    size_t e = left >= block ? block : left / 8 * 8;
    uint32_t n = (uint32_t(c[at]) << 24) | (uint32_t(c[at+1]) << 16) | (uint32_t(c[at+2]) << 8) | c[at+3];
    offsets.push_back(uint32_t(at)); last = uint32_t(e); at += 4 + n; left -= e;
  }
  std::vector<uint8_t> frame(pixels * element, 0xa5);
  std::memcpy(frame.data() + pixels * element - left * element, c.data() + at, left * element);
  metal::atomic_uint failed[2] = {}; // corrupt, declined
  const uint blocks = uint(offsets.size()), chunk_size = uint(c.size());
  for (uint g = 0; g < (blocks + 1) / 2; ++g)
    run_group(64, [&](uint t) {
      msl::bslz4_decode(c.data(), chunk_size, offsets.data(), blocks, block, last, element,
                        frame.data(), failed, g, t / 32, t % 32, 32);
    });
  if (failed[0].v.load()) { std::printf("decode failed on %u blocks\n", failed[0].v.load()); std::exit(1); }
  if (failed[1].v.load()) { std::printf("decode declined %u blocks\n", failed[1].v.load()); std::exit(1); }
  return frame;
}

int main(int argc, char **argv) {
  int bad = 0;
  // Synthetic frames across the strips, as test_dext_walk's sizes.
  const int sizes[][2] = {{1, 1}, {5, 7}, {40, 1}, {1, 40}, {128, 108}, {129, 109}, {150, 230}, {300, 217}};
  std::mt19937 rng(3);
  for (auto &s : sizes)
    for (double mean : {0.3, 2.0, 12.0}) {
      const int h = s[0], w = s[1];
      std::poisson_distribution<int> bg(mean);
      std::vector<uint16_t> f(size_t(h) * w);
      for (auto &p : f) p = uint16_t(bg(rng));
      for (int k = 0; k < h * w / 300 + 2; ++k) {
        int ci = rng() % h, cj = rng() % w;
        for (int di = -3; di <= 3; ++di) for (int dj = -3; dj <= 3; ++dj) {
          int i = ci + di, j = cj + dj; if (i < 0 || j < 0 || i >= h || j >= w) continue;
          f[size_t(i) * w + j] = uint16_t(std::min(65533.0, f[size_t(i) * w + j] + 400.0 * std::exp(-(di*di+dj*dj)/3.0)));
        }
      }
      for (auto &p : f) if (rng() % 200 == 0) p = 0xfffe;
      std::vector<SignalPixel> a; dext<uint16_t>(f.data(), a, h, w);
      auto b = walk(f, h, w);
      if (!same(a, b)) { ++bad; std::printf("walk differs: %d x %d mean %.1f (%zu vs %zu)\n", h, w, mean, a.size(), b.size()); }
      // And the frame through bitshuffle, decoded by the kernel.
      for (size_t blk : {size_t(8), size_t(64), size_t(0)}) {
        std::vector<uint8_t> c(12 + bshuf_compress_lz4_bound(f.size(), 2, blk));
        uint64_t bytes = f.size() * 2; uint32_t bb = uint32_t(blk * 2);
        for (int i = 0; i < 8; ++i) c[i] = uint8_t(bytes >> (56 - 8 * i));
        for (int i = 0; i < 4; ++i) c[8 + i] = uint8_t(bb >> (24 - 8 * i));
        c.resize(12 + bshuf_compress_lz4(f.data(), c.data() + 12, f.size(), 2, blk));
        auto d = decode(c, 2, f.size());
        if (std::memcmp(d.data(), f.data(), d.size())) { ++bad; std::printf("decode differs: %d x %d block %zu\n", h, w, blk); }
      }
    }
  std::printf("synthetic: %d differ\n", bad);
  // Real frames, if a data file is given.
  if (argc >= 3) {
    hid_t file = H5Fopen(argv[1], H5F_ACC_RDONLY, H5P_DEFAULT), d = H5Dopen2(file, argv[2], H5P_DEFAULT);
    hsize_t dims[3]; H5Sget_simple_extent_dims(H5Dget_space(d), dims, nullptr);
    const size_t frames = std::min<size_t>(dims[0], argc > 3 ? atoi(argv[3]) : 10), h = dims[1], w = dims[2];
    size_t pixels_total = 0; int real_bad = 0;
    for (size_t k = 0; k < frames; ++k) {
      hsize_t off[3] = {k, 0, 0}, sz = 0; H5Dget_chunk_storage_size(d, off, &sz);
      std::vector<uint8_t> c(sz); uint32_t filt = 0; H5Dread_chunk(d, H5P_DEFAULT, off, &filt, c.data());
      std::vector<uint8_t> ref(h * w * 2); mxi::decompress::image(c, "bslz4", 16, h, w, ref);
      auto dec = decode(c, 2, h * w);
      if (dec != ref) { ++real_bad; std::printf("frame %zu: decode differs\n", k); continue; }
      std::vector<uint16_t> f(h * w); std::memcpy(f.data(), dec.data(), dec.size());
      std::vector<SignalPixel> a; dext<uint16_t>(f.data(), a, h, w);
      auto b = walk(f, int(h), int(w));
      pixels_total += a.size();
      if (!same(a, b)) { ++real_bad; std::printf("frame %zu: walk differs (%zu vs %zu)\n", k, a.size(), b.size()); }
    }
    std::printf("real: %zu frames of %zu x %zu, %zu signal pixels, %d differ\n", frames, h, w, pixels_total, real_bad);
    bad += real_bad;
  }
  return bad != 0;
}

// Decompressing on the device against decompressing on the CPU, on real
// frames: the question is whether sending a bitshuffle chunk over PCIe and
// decoding it on the card beats decoding on the CPU and sending the frame,
// which is what mxi find --gpu does. bslz4_device.hh has the decoder. On
// Metal there is no PCIe: the question is the GPU's decode time against a
// CPU thread's, and whether the threads it frees are worth having.
//
//   bench_bslz4_gpu master.nxs [frames [workers]]
//
// Every frame is checked: the device's frame read back and compared with
// decompress::image()'s, byte for byte, before any time is reported. Times are
// medians, one frame at a time on one stream: the CPU's decode by its clock,
// the uploads and the kernel by the device's. A frame with a block the device
// declines (compressed less than twice) is counted and left to the CPU.
//
// With workers, the same frames decoded again by that many threads at once,
// each with its own decoder, and then by that many CPU threads: frames a
// second of wall time, the GPU's against the CPU's. That is the comparison
// that matters, a GPU being one device shared by every worker.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "bslz4_gpu.hh"
#include "decompress.hh"
#include "image_series.hh"

namespace {

double median(std::vector<double> v) {
  if (v.empty())
    return 0.0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

} // namespace

int main(int argc, char **argv) {
  if (argc < 2 || argc > 4) {
    std::printf("usage: bench_bslz4_gpu master.nxs [frames [workers]]\n");
    return 2;
  }
  const std::size_t wanted =
      argc >= 3 ? static_cast<std::size_t>(std::atol(argv[2])) : 200;
  const std::size_t workers =
      argc == 4 ? static_cast<std::size_t>(std::atol(argv[3])) : 0;

  auto series = mxi::series::nxmx(argv[1]);
  mxi::series::Info info;
  if (!series->try_open(&info)) {
    std::printf("cannot open %s\n", argv[1]);
    return 2;
  }
  auto reader = series->reader();
  std::vector<std::string> keys = series->ready();
  if (keys.size() > wanted)
    keys.resize(wanted);

  using mxi::gpu::bslz4::Decoder;
  if (!Decoder::available()) {
    std::printf("no CUDA device available\n");
    return 77;
  }
  Decoder decoder;
  std::uint8_t *chunk = nullptr, *frame = nullptr;
  std::size_t chunk_capacity = 0, frame_bytes = 0;
  std::vector<std::uint8_t> back;
  std::vector<double> cpu, frame_up, chunk_up, decode, ratio;
  std::size_t checked = 0, skipped = 0, declined = 0;
  std::uint32_t bits = 0;
  std::size_t height = 0, width = 0;
  // Every chunk kept, pinned, for the workers.
  std::vector<std::uint8_t *> kept;
  std::vector<std::size_t> kept_size;

  for (const std::string &key : keys) {
    mxi::series::Frame f;
    if (!reader->read(key, &f))
      continue;
    if (f.algorithm != "bslz4") {
      ++skipped;
      continue;
    }
    bits = f.bit_depth;
    height = f.height;
    width = f.width;
    const std::size_t pixels = f.height * f.width;
    const std::size_t bytes = pixels * (f.bit_depth / 8);
    if (f.data.size() > chunk_capacity) {
      Decoder::unpin(chunk);
      chunk = static_cast<std::uint8_t *>(Decoder::pinned(f.data.size()));
      chunk_capacity = f.data.size();
    }
    if (bytes != frame_bytes) {
      Decoder::unpin(frame);
      frame = static_cast<std::uint8_t *>(Decoder::pinned(bytes));
      frame_bytes = bytes;
      back.resize(bytes);
    }
    if (chunk == nullptr || frame == nullptr) {
      std::printf("pinned memory refused\n");
      return 1;
    }
    std::memcpy(chunk, f.data.data(), f.data.size());

    // As mxi find --gpu does now: the CPU decodes, the frame goes over.
    const auto t0 = std::chrono::steady_clock::now();
    mxi::decompress::image(
        std::span<const std::uint8_t>(chunk, f.data.size()), "bslz4",
        f.bit_depth, f.height, f.width,
        std::span<std::uint8_t>(frame, bytes));
    const auto t1 = std::chrono::steady_clock::now();
    cpu.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
    frame_up.push_back(decoder.upload(frame, bytes));

    // The chunk goes over, the device decodes.
    mxi::gpu::bslz4::Times t;
    try {
      t = decoder.decode(chunk, f.data.size(), f.bit_depth / 8, pixels);
    } catch (const std::runtime_error &e) {
      std::printf("frame %s: %s\n", key.c_str(), e.what());
      return 1;
    }
    if (t.declined > 0) {
      ++declined;
      continue;
    }
    decoder.download(back.data(), bytes);
    if (std::memcmp(back.data(), frame, bytes) != 0) {
      std::printf("frame %s: the device's frame differs from the CPU's\n",
                  key.c_str());
      return 1;
    }
    ++checked;
    chunk_up.push_back(t.upload);
    decode.push_back(t.decode);
    ratio.push_back(static_cast<double>(bytes) /
                    static_cast<double>(f.data.size()));
    if (workers > 0) {
      auto *copy = static_cast<std::uint8_t *>(Decoder::pinned(f.data.size()));
      if (copy == nullptr) {
        std::printf("pinned memory refused\n");
        return 1;
      }
      std::memcpy(copy, f.data.data(), f.data.size());
      kept.push_back(copy);
      kept_size.push_back(f.data.size());
    }
  }
  Decoder::unpin(chunk);
  Decoder::unpin(frame);
  if (checked == 0) {
    std::printf("no bslz4 frames read (%zu not bslz4)\n", skipped);
    return 1;
  }

  const double c = median(cpu), fu = median(frame_up), cu = median(chunk_up),
               d = median(decode);
  std::printf("%s: %zu frames of %llu x %llu, %u-bit, all decoded on the "
              "device (%s) to the CPU's bytes\n",
              argv[1], checked, static_cast<unsigned long long>(info.height),
              static_cast<unsigned long long>(info.width), bits,
              Decoder::backend());
  std::printf("  compressed %.1fx\n", median(ratio));
  std::printf("  now:      CPU decode %.2f ms (one thread), frame upload %.2f "
              "ms\n",
              c, fu);
  std::printf("  device:   chunk upload %.2f ms, decode kernel %.2f ms\n", cu,
              d);
  std::printf("  the copy engine's share a frame, %.2f ms against %.2f: the "
              "upload alone allows %.0f frames/s now, %.0f compressed\n",
              cu, fu, fu > 0 ? 1000.0 / fu : 0.0, cu > 0 ? 1000.0 / cu : 0.0);
  std::printf("  the decode kernel's %.2f ms is the card's to spend beside the "
              "threshold's\n",
              d);
  if (declined > 0)
    std::printf("  %zu frames had a block the device declined, compressed "
                "less than twice: the CPU's\n",
                declined);

  // The aggregate: the same frames by `workers` threads at once, through the
  // GPU and then on the CPU.
  if (workers > 0 && !kept.empty()) {
    const std::size_t pixels = height * width;
    const std::uint32_t element = bits / 8;
    std::atomic<std::size_t> next{0}, gpu_declined{0};
    std::atomic<bool> broken{false};
    const auto gpu_start = std::chrono::steady_clock::now();
    {
      std::vector<std::thread> pool;
      for (std::size_t w = 0; w < workers; ++w)
        pool.emplace_back([&] {
          try {
            Decoder mine;
            for (std::size_t k; (k = next.fetch_add(1)) < kept.size();) {
              const mxi::gpu::bslz4::Times t =
                  mine.decode(kept[k], kept_size[k], element, pixels);
              if (t.declined > 0)
                gpu_declined.fetch_add(1);
            }
          } catch (const std::exception &e) {
            std::printf("a worker: %s\n", e.what());
            broken = true;
          }
        });
      for (std::thread &t : pool)
        t.join();
    }
    const double gpu_s = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - gpu_start)
                             .count();
    next = 0;
    const auto cpu_start = std::chrono::steady_clock::now();
    {
      std::vector<std::thread> pool;
      for (std::size_t w = 0; w < workers; ++w)
        pool.emplace_back([&] {
          std::vector<std::uint8_t> out(pixels * element);
          for (std::size_t k; (k = next.fetch_add(1)) < kept.size();)
            mxi::decompress::image(
                std::span<const std::uint8_t>(kept[k], kept_size[k]),
                "bslz4", bits, height, width, out);
        });
      for (std::thread &t : pool)
        t.join();
    }
    const double cpu_s = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - cpu_start)
                             .count();
    for (std::uint8_t *p : kept)
      Decoder::unpin(p);
    if (broken)
      return 1;
    const double n = static_cast<double>(kept.size());
    std::printf("\n%zu workers at once, %zu frames, wall:\n", workers,
                kept.size());
    std::printf("  through the GPU   %8.1f frames/s  (%zu declined)\n",
                n / gpu_s, gpu_declined.load());
    std::printf("  on the CPU        %8.1f frames/s\n", n / cpu_s);
  }
  return 0;
}

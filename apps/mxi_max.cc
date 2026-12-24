// mxi max: the largest count on any valid pixel of a series, and whether it
// would fit in 16 bits.
//
// Metal's threshold takes 16-bit frames only, Apple's GPUs having no double
// precision, and many detectors write 32-bit frames whose counts, the dose
// kept down for radiation damage, never come near 65535. If no valid pixel of
// a series reaches 0xFFFD -- the values above it the 16-bit markers -- its
// frames can be narrowed to 16 bits and thresholded on the GPU,
// mxi find --gpu --gpu-force, losing nothing. This says whether that is so: it
// reads and decompresses every frame on every core, as mxi readtest does, and
// takes the largest value that is not a marker: max() - 1 a bad pixel, max() a
// tile join, in the pixel's width.

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <mutex>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "args.hh"
#include "decompress.hh"
#include "experiment_images.hh"
#include "expt.hh"
#include "image_series.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "parallel.hh"
#include "rflx.hh"

namespace {

double now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

//: The first value 16-bit data reserves: 0xFFFD and above are markers.
constexpr std::uint64_t kSixteenBitLimit = 0xFFFD;

//: The largest value in a frame that is not a marker, and how many pixels are
//: each marker: max() - 1 a bad pixel, max() a tile join -- 0xfffe and 0xffff
//: in 16 bits, 0xfffffffe and 0xffffffff in 32 -- neither a count. One pass, a
//: loop with no branch the compiler can make SIMD.
template <typename T>
void scan(const std::uint8_t *bytes, std::size_t n, std::uint64_t *largest,
          std::uint64_t *bad, std::uint64_t *joins, std::uint64_t *over) {
  const T *pixels = reinterpret_cast<const T *>(bytes);
  const T join = static_cast<T>(~T{0}), dead = static_cast<T>(join - 1);
  T best = 0;
  std::uint64_t dead_n = 0, join_n = 0, above = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const T v = pixels[i];
    dead_n += v == dead;
    join_n += v == join;
    const T real = v >= dead ? T{0} : v;
    above += static_cast<std::uint64_t>(real) >= kSixteenBitLimit;
    best = std::max(best, real);
  }
  *largest = best;
  *bad = dead_n;
  *joins = join_n;
  *over = above;
}

bool looks_like_json(const std::string &path) {
  std::FILE *file = std::fopen(path.c_str(), "rb");
  if (file == nullptr)
    return false;
  std::int32_t c = 0;
  while ((c = std::fgetc(file)) != EOF && std::isspace(c))
    ;
  std::fclose(file);
  return c == '{';
}

const char *kUsage =
    "usage: mxi max EXPT|MASTER [-j N]\n"
    "  -j, --threads N   threads for everything this does in parallel; 0, "
    "every\n"
    "                    core this job may use (0)\n"
    "  The largest count on any valid pixel of the images -- those an "
    "experiment\n"
    "  list names, or a master given itself -- and whether it fits in 16 "
    "bits:\n"
    "  below 0xFFFD, the values above being the 16-bit markers. If it does,\n"
    "  mxi find --gpu --gpu-force can threshold 32-bit frames on a GPU that "
    "takes\n"
    "  16 bits only. Exits 0 if it fits, 1 if not.\n";

} // namespace

// The program's entry, run by mxi (max) -- apps/mxi.cc.
int mxi_max_main(int argc, char **argv) {
  using namespace mxi;
  // Mirrored to mxi_max.log in the working directory, as every mxi program and
  // DIALS's own do; not for a run that only asks for help.
  if (!only_asks_for_help(argc, argv))
    mirror_to_log("mxi_max.log");
  const std::set<std::string> known = {"-j", "--threads", "--help"};
  const std::set<std::string> takes_value = {"-j", "--threads"};
  const Arguments args = parse_arguments(argc, argv, known, takes_value);
  if (args.has("--help")) {
    mxi::print("%s", kUsage);
    return 0;
  }
  if (!args.ok || args.positional.size() != 1) {
    if (!args.ok)
      mxi::eprint("mxi max: %s\n", args.error.c_str());
    mxi::eprint("%s", kUsage);
    return 2;
  }
  try {
    // An experiment list -- JSON, or a .rflx, which is HDF5 and does not
    // look like JSON: taken for the NXmx master itself, a .rflx made mxi_max
    // open it as one and fail on /entry/data (Graeme) -- names its images by
    // each experiment's image file, as mxi_find reads them; the first sweep's,
    // saying so when there are others.
    std::string master = args.positional[0];
    if (looks_like_json(master) || rflx::has_experiments(master)) {
      const std::size_t n = read_experiments(master).experiments.size();
      std::set<std::string> files;
      std::string first;
      for (std::size_t i = 0; i < n; ++i) {
        const mxi::ExperimentImages e =
            mxi::experiment_images(args.positional[0], i);
        if (!e.has_imageset || e.templated || e.image_file.empty())
          continue;
        if (first.empty())
          first = e.image_file;
        files.insert(e.image_file);
      }
      if (first.empty())
        throw std::runtime_error(args.positional[0] +
                                 " names no single NXmx file for its images");
      master = first;
      if (files.size() > 1)
        mxi::print("%s names %zu image files; the first sweep's, %s\n",
                   args.positional[0].c_str(), files.size(), master.c_str());
    }
    // -j/--threads, as every command takes it (args.cc), or every core this
    // job may use (parallel.hh).
    const std::size_t threads = mxi::parallel_threads();

    std::unique_ptr<mxi::series::Series> s = mxi::series::nxmx(master);
    mxi::series::Info info;
    if (!s->try_open(&info))
      throw std::runtime_error("cannot open " + master + " as an NXmx series");
    // The frames the series has, by its own keys, as mxi_find reads them: not
    // 0 to info.images - 1, the data's declared extent, which a converted
    // master's virtual dataset can make longer than its mappings cover --
    // those frames are in no file, and asked for, the reader throws.
    const std::vector<std::string> keys = s->ready();
    const auto frames = static_cast<std::uint64_t>(keys.size());

    std::atomic<std::uint64_t> next{0}, read_frames{0}, bad_total{0},
        join_total{0}, over_total{0};
    std::mutex best_mutex;
    std::uint64_t best = 0, best_frame = 0;
    std::uint32_t bit_depth = 0;
    std::string failure;
    const double t0 = now();
    std::vector<std::thread> workers;
    for (std::size_t w = 0; w < threads; ++w)
      workers.emplace_back([&] {
        try {
          std::unique_ptr<mxi::series::Reader> reader = s->reader();
          mxi::series::Frame frame;
          std::vector<std::uint8_t> out;
          for (std::uint64_t f = next.fetch_add(1); f < frames;
               f = next.fetch_add(1)) {
            if (!reader->read(keys[static_cast<std::size_t>(f)], &frame))
              continue; // never written
            const std::size_t h = frame.height, wd = frame.width;
            const std::size_t bytes =
                mxi::decompress::frame_bytes(h, wd, frame.bit_depth);
            out.resize(bytes);
            mxi::decompress::image(frame.data, frame.algorithm, frame.bit_depth,
                                   h, wd, {out.data(), out.size()});
            mxi::series::apply_pixel_mask(frame, {out.data(), out.size()});
            std::uint64_t largest = 0, bad = 0, joins = 0, over = 0;
            if (frame.bit_depth == 16)
              scan<std::uint16_t>(out.data(), h * wd, &largest, &bad, &joins,
                                  &over);
            else if (frame.bit_depth == 32)
              scan<std::uint32_t>(out.data(), h * wd, &largest, &bad, &joins,
                                  &over);
            else
              throw std::runtime_error(std::to_string(frame.bit_depth) +
                                       "-bit pixels");
            bad_total.fetch_add(bad);
            join_total.fetch_add(joins);
            over_total.fetch_add(over);
            read_frames.fetch_add(1);
            const std::lock_guard<std::mutex> lock(best_mutex);
            bit_depth = frame.bit_depth;
            if (largest > best || (largest == best && f < best_frame)) {
              best = largest;
              best_frame = std::stoull(keys[static_cast<std::size_t>(f)]);
            }
          }
        } catch (const std::exception &e) {
          const std::lock_guard<std::mutex> lock(best_mutex);
          if (failure.empty())
            failure = e.what();
          next.store(frames);
        }
      });
    for (std::thread &t : workers)
      t.join();
    if (!failure.empty())
      throw std::runtime_error(failure);
    const double wall = now() - t0;

    const bool fits = best < kSixteenBitLimit;
    mxi::print("mxi max: %s, %" PRIu64
               " frames of %u-bit pixels read in %.2f s on "
               "%zu thread%s\n",
               master.c_str(), static_cast<std::uint64_t>(read_frames.load()),
               bit_depth, wall, threads, threads == 1 ? "" : "s");
    mxi::print("  the largest count on a valid pixel: %" PRIu64 " (0x%" PRIx64
               "), on image %" PRIu64 "\n",
               static_cast<std::uint64_t>(best),
               static_cast<std::uint64_t>(best),
               static_cast<std::uint64_t>(best_frame + 1));
    mxi::print("  pixels marked bad: %" PRIu64 "; tile joins: %" PRIu64
               "; valid pixels at "
               "0xFFFD or "
               "above: %" PRIu64 "\n",
               static_cast<std::uint64_t>(bad_total.load()),
               static_cast<std::uint64_t>(join_total.load()),
               static_cast<std::uint64_t>(over_total.load()));
    if (bit_depth == 16)
      mxi::print("  16-bit already: mxi find --gpu takes it as it is\n");
    else if (fits)
      mxi::print("  fits in 16 bits: mxi find --gpu --gpu-force can take it "
                 "on a GPU of 16 "
                 "bits only\n");
    else
      mxi::print("  does not fit in 16 bits: for a GPU of 16 bits only, "
                 "threshold it on the "
                 "CPU\n");
    return fits ? 0 : 1;
  } catch (const std::exception &e) {
    mxi::eprint("mxi max: %s\n", e.what());
    return 2;
  }
}

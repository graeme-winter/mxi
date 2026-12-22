// The extended dispersion threshold a row at a time on the GPU: dext_stream's
// running sums, laid out for SIMT. A sketch under evaluation (docs/gpu.md,
// "The threshold a row at a time on the device"); the three kernels and the
// fused tile stay the default.
//
// The three kernels sum each window pixel by pixel -- 49 loads a pixel for
// stage 0, 25 for stage 1, 121 for stage 2 -- and on the RTX 4060 that is the
// limit, 8.9 ms a 16M frame (docs/outstanding.md item 35). Here each thread of
// a block owns one column of a vertical strip and walks down it a row at a
// time, keeping its column's sums -- stage 0's count, sum and sum of squares
// over 7 rows, stage 2's background count and sum over 11 -- in registers: a
// row in, a row out. Along the row the block publishes its columns' sums to
// shared memory and each thread adds its 7 or 11 neighbours'. The erosion is
// two bit histories in a register: the row's 5-wide AND, then the last 5 of
// those. So the work a pixel is constant in the windows' sizes, and each pixel
// is read from device memory once and from L1 a few times after.
//
// One block, kThreads threads, owns kOut columns of output and kRows rows. It
// loads kHalo columns either side and walks from kHalo rows above to kHalo
// below, because the windows nest: stage 2's 11 x 11 reads stage 1's mask 5
// out, stage 1's 5 x 5 reads stage 0's 2 further, and stage 0's 7 x 7 the
// pixels 3 further, 10 in all. A column outside the frame is loaded as masked,
// which is exact: a masked pixel adds nothing to a sum, as dext() leaves out a
// pixel outside the frame; stage 0 marks it, so the erosion passes over it, as
// dext()'s skips a neighbour outside the frame. A row outside the frame is
// left out of the sums, and the erosion's history takes it as passing.
//
// The phases are functions of one thread each, compiled for the host and the
// device alike: the CUDA kernel runs them across its threads with a barrier
// between, and walk_emulated() runs them thread by thread on the CPU, which is
// how test_dext_walk checks this against dext() without a GPU. The sums are
// integers, the same in any order and wrapping alike. The tests are dext()'s,
// operation for operation, with the device's rounding intrinsics in place of
// the operators: nvcc fuses a multiply and an add by default (--fmad=true),
// rounding once where dext() rounds twice, and the intrinsics are never fused.

#ifndef MXI_DEXT_WALK_HH
#define MXI_DEXT_WALK_HH

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "dext.hh"
#include "signal_pixel.hh"

#ifdef __CUDACC__
#define DEXT_WALK_HD __host__ __device__
#else
#define DEXT_WALK_HD
#endif

namespace mxi::dext_walk {

constexpr std::int32_t kHalo = 10;     // 3 + 2 + 5: the windows, nested
constexpr std::int32_t kThreads = 128; // a block: one column a thread
constexpr std::int32_t kOut = kThreads - 2 * kHalo; // 108 columns of output
constexpr std::int32_t kRows = 128;    // rows of output a block walks

template <typename T> DEXT_WALK_HD constexpr T masked_value() {
  return static_cast<T>(~T(0) - 1);
}

// region: dext()'s arithmetic, never fused

DEXT_WALK_HD inline float mul(float a, float b) {
#ifdef __CUDA_ARCH__
  return __fmul_rn(a, b);
#else
  return a * b;
#endif
}
DEXT_WALK_HD inline double mul(double a, double b) {
#ifdef __CUDA_ARCH__
  return __dmul_rn(a, b);
#else
  return a * b;
#endif
}
DEXT_WALK_HD inline float add(float a, float b) {
#ifdef __CUDA_ARCH__
  return __fadd_rn(a, b);
#else
  return a + b;
#endif
}
DEXT_WALK_HD inline double add(double a, double b) {
#ifdef __CUDA_ARCH__
  return __dadd_rn(a, b);
#else
  return a + b;
#endif
}
DEXT_WALK_HD inline float sub(float a, float b) {
#ifdef __CUDA_ARCH__
  return __fsub_rn(a, b);
#else
  return a - b;
#endif
}
DEXT_WALK_HD inline double sub(double a, double b) {
#ifdef __CUDA_ARCH__
  return __dsub_rn(a, b);
#else
  return a - b;
#endif
}
DEXT_WALK_HD inline float divide(float a, float b) {
#ifdef __CUDA_ARCH__
  return __fdiv_rn(a, b);
#else
  return a / b;
#endif
}
DEXT_WALK_HD inline double divide(double a, double b) {
#ifdef __CUDA_ARCH__
  return __ddiv_rn(a, b);
#else
  return a / b;
#endif
}
DEXT_WALK_HD inline float root(float a) {
#ifdef __CUDA_ARCH__
  return __fsqrt_rn(a);
#else
  return std::sqrt(a);
#endif
}
DEXT_WALK_HD inline double root(double a) {
#ifdef __CUDA_ARCH__
  return __dsqrt_rn(a);
#else
  return std::sqrt(a);
#endif
}

// dext.cc's dispersion test, as it is written there:
//   (m * s2 - s * s - s * (m - 1)) > (s * sigma_b * sqrt(2 * (m - 1)))
// left to right, each operation rounded.
template <typename R> DEXT_WALK_HD inline bool dispersion(R m, R s, R s2) {
  const R sigma_b = R(6.0);
  const R m1 = sub(m, R(1));
  const R lhs = sub(sub(mul(m, s2), mul(s, s)), mul(s, m1));
  const R rhs = mul(mul(s, sigma_b), root(mul(R(2), m1)));
  return lhs > rhs;
}

// And its Poisson test: p >= (mean + sigma_s * sqrt(mean)).
template <typename R> DEXT_WALK_HD inline bool poisson(R p, R mean) {
  const R sigma_s = R(3.0);
  return p >= add(mean, mul(sigma_s, root(mean)));
}

// endregion

//: What a block shares, a row's worth, rewritten every row.
template <typename T> struct Shared {
  using W = accumulator_t<T>;
  W m[kThreads], i[kThreads], i2[kThreads]; // stage 0's column sums
  std::uint8_t signal0[kThreads];           // stage 0's answer: signal, masked
  W bm[kThreads], bi[kThreads];             // stage 2's column sums
};

//: What a thread keeps, walking down its column.
template <typename T> struct Column {
  using W = accumulator_t<T>;
  W m = 0, i = 0, i2 = 0; // stage 0: rows a - 3 .. a + 3
  W bm = 0, bi = 0;       // stage 2: background, rows c - 5 .. c + 5
  // The last five rows' 5-wide ANDs of stage 0, newest in bit 0; a row
  // outside the frame, or not yet walked, passes.
  std::uint32_t across = 0x1fu;
  // The last twelve rows' eroded mask, newest in bit 0: row b in bit 0, row
  // c = b - 5 in bit 5, the row c - 6 leaving stage 2's window in bit 11.
  std::uint32_t eroded = 0u;
};

//: Where a block is and what it walks. Rows are absolute; `t` is the newest.
struct Strip {
  std::int32_t height = 0, width = 0;
  std::int32_t c0 = 0;           // the first column of output
  std::int32_t r0 = 0, r1 = 0;   // rows of output, [r0, r1)
  std::int32_t start = 0;        // the first row walked: max(0, r0 - 10)
  std::int32_t a_lo = 0, a_hi = 0; // stage 0's rows
  std::int32_t b_lo = 0, b_hi = 0; // stage 1's
  std::int32_t last = 0;         // the last row walked, as t
};

DEXT_WALK_HD inline Strip strip(std::int32_t height, std::int32_t width,
                                std::int32_t bx, std::int32_t by) {
  Strip s;
  s.height = height;
  s.width = width;
  s.c0 = bx * kOut;
  s.r0 = by * kRows;
  s.r1 = s.r0 + kRows < height ? s.r0 + kRows : height;
  s.start = s.r0 - kHalo > 0 ? s.r0 - kHalo : 0;
  s.a_lo = s.r0 - 7 > 0 ? s.r0 - 7 : 0;
  s.a_hi = s.r1 + 7 < height ? s.r1 + 7 : height;
  s.b_lo = s.r0 - 5 > 0 ? s.r0 - 5 : 0;
  s.b_hi = s.r1 + 5 < height ? s.r1 + 5 : height;
  s.last = s.r1 - 1 + kHalo;
  return s;
}

//: Pixel (row, the thread's column), masked outside the frame.
template <typename T>
DEXT_WALK_HD inline T pixel(const T *frame, const Strip &s, std::int32_t row,
                            std::int32_t x) {
  const std::int32_t j = s.c0 - kHalo + x;
  if (j < 0 || j >= s.width)
    return masked_value<T>();
  return frame[static_cast<std::size_t>(row) * static_cast<std::size_t>(s.width) +
               static_cast<std::size_t>(j)];
}

// region: the phases, one thread each, for row t

//: Phase 1. Row t into stage 0's column sums and, at stage 0's row a = t - 3,
//: row a - 4 out of them; the sums published.
template <typename T>
DEXT_WALK_HD inline void phase1(Shared<T> &sh, Column<T> &col, const T *frame,
                                const Strip &s, std::int32_t t,
                                std::int32_t x) {
  using W = accumulator_t<T>;
  const T masked = masked_value<T>();
  if (t < s.height) {
    const T v = pixel(frame, s, t, x);
    const W valid = v < masked ? W(1) : W(0);
    const W p = valid * static_cast<W>(v);
    col.m += valid;
    col.i += p;
    col.i2 += p * p;
  }
  const std::int32_t a = t - 3;
  if (a >= s.a_lo && a < s.a_hi && a - 4 >= s.start) {
    const T v = pixel(frame, s, a - 4, x);
    const W valid = v < masked ? W(1) : W(0);
    const W p = valid * static_cast<W>(v);
    col.m -= valid;
    col.i -= p;
    col.i2 -= p * p;
  }
  sh.m[x] = col.m;
  sh.i[x] = col.i;
  sh.i2[x] = col.i2;
}

//: Phase 2. Stage 0 at row a: the 7-wide window along the row of the column
//: sums, the dispersion test; signal or masked published. Threads 3 to
//: kThreads - 4, the columns whose window the block holds.
template <typename T>
DEXT_WALK_HD inline void phase2(Shared<T> &sh, const T *frame, const Strip &s,
                                std::int32_t t, std::int32_t x) {
  using W = accumulator_t<T>;
  using R = real_t<T>;
  const std::int32_t a = t - 3;
  if (a < s.a_lo || a >= s.a_hi || x < 3 || x >= kThreads - 3)
    return;
  W m = 0, i = 0, i2 = 0;
  for (std::int32_t d = -3; d <= 3; ++d) {
    m += sh.m[x + d];
    i += sh.i[x + d];
    i2 += sh.i2[x + d];
  }
  bool signal = false;
  if (m >= 2)
    signal = dispersion(static_cast<R>(m), static_cast<R>(i),
                        static_cast<R>(i2));
  const bool masked = pixel(frame, s, a, x) >= masked_value<T>();
  sh.signal0[x] = (signal || masked) ? 1 : 0;
}

//: Phase 3. Stage 1 at row b = t - 5: row a's 5-wide AND into the history,
//: the erosion over its five rows, row b into stage 2's background sums; and,
//: at stage 2's row c = t - 10, row c - 6 out of them. The sums published.
template <typename T>
DEXT_WALK_HD inline void phase3(Shared<T> &sh, Column<T> &col, const T *frame,
                                const Strip &s, std::int32_t t,
                                std::int32_t x) {
  using W = accumulator_t<T>;
  const T masked = masked_value<T>();
  const std::int32_t a = t - 3, b = t - 5, c = t - 10;

  // Row a's AND across, where the block holds the five columns; a row stage 0
  // did not reach passes. Only columns 5 to kThreads - 6 are ever read.
  std::uint32_t across = 1u;
  if (a >= s.a_lo && a < s.a_hi && x >= 2 && x < kThreads - 2)
    across = (sh.signal0[x - 2] & sh.signal0[x - 1] & sh.signal0[x] &
              sh.signal0[x + 1] & sh.signal0[x + 2])
                 ? 1u
                 : 0u;
  col.across = ((col.across << 1) | across) & 0x1fu;

  if (b >= s.b_lo && b < s.b_hi) {
    const T v = pixel(frame, s, b, x);
    const bool eroded = v >= masked || col.across == 0x1fu;
    col.eroded = ((col.eroded << 1) | (eroded ? 1u : 0u)) & 0xfffu;
    const W valid = (v < masked && !eroded) ? W(1) : W(0);
    col.bm += valid;
    col.bi += valid * static_cast<W>(v);
  } else {
    col.eroded = (col.eroded << 1) & 0xfffu;
  }

  if (c >= s.r0 && c < s.r1 && c - 6 >= s.b_lo) {
    const T v = pixel(frame, s, c - 6, x);
    const bool eroded = ((col.eroded >> 11) & 1u) != 0u;
    const W valid = (v < masked && !eroded) ? W(1) : W(0);
    col.bm -= valid;
    col.bi -= valid * static_cast<W>(v);
  }
  sh.bm[x] = col.bm;
  sh.bi[x] = col.bi;
}

//: Stage 2's answer for one pixel.
struct Verdict {
  bool signal = false;
  std::uint32_t value = 0;
  float background = 0.0f;
  std::uint16_t population = 0;
};

//: Phase 4. Stage 2 at row c: where a counting pixel survived the erosion,
//: the 11-wide window along the row of the background sums and the Poisson
//: test. Threads kHalo to kHalo + kOut - 1, the output's columns.
template <typename T>
DEXT_WALK_HD inline Verdict phase4(const Shared<T> &sh, const Column<T> &col,
                                    const T *frame, const Strip &s,
                                    std::int32_t t, std::int32_t x) {
  using W = accumulator_t<T>;
  using R = real_t<T>;
  Verdict d;
  const std::int32_t c = t - 10;
  const std::int32_t j = s.c0 - kHalo + x;
  if (c < s.r0 || c >= s.r1 || x < kHalo || x >= kHalo + kOut ||
      j >= s.width)
    return d;
  const T v = pixel(frame, s, c, x);
  const T p = v >= masked_value<T>() ? T(0) : v;
  if (!(p > 0 && ((col.eroded >> 5) & 1u)))
    return d;
  W m = 0, i = 0;
  for (std::int32_t k = -5; k <= 5; ++k) {
    m += sh.bm[x + k];
    i += sh.bi[x + k];
  }
  const R mean =
      m >= 2 ? divide(static_cast<R>(i), static_cast<R>(m)) : R(0);
  d.signal = poisson(static_cast<R>(p), mean);
  d.value = static_cast<std::uint32_t>(p);
  d.background = static_cast<float>(mean);
  d.population = static_cast<std::uint16_t>(m);
  return d;
}

// endregion

//: Blocks across and down for a frame.
inline std::int32_t blocks_across(std::int32_t width) {
  return (width + kOut - 1) / kOut;
}
inline std::int32_t blocks_down(std::int32_t height) {
  return (height + kRows - 1) / kRows;
}

//: The kernel's work on the CPU, block by block, phase by phase across the
//: block's threads as the barriers order it; the pixels in raster order, as
//: the device's are once sorted. For tests: it is a model of the kernel, not
//: a fast path.
template <typename T>
std::int32_t walk_emulated(const T *frame, std::vector<SignalPixel> &out,
                           std::size_t height, std::size_t width) {
  out.clear();
  if (frame == nullptr || height == 0 || width == 0 ||
      height > 0x7fffffffu / width)
    return -1;
  const std::int32_t h = static_cast<std::int32_t>(height);
  const std::int32_t w = static_cast<std::int32_t>(width);
  std::vector<Shared<T>> shared(1);
  std::vector<Column<T>> columns(kThreads);
  for (std::int32_t by = 0; by < blocks_down(h); ++by)
    for (std::int32_t bx = 0; bx < blocks_across(w); ++bx) {
      const Strip s = strip(h, w, bx, by);
      Shared<T> &sh = shared[0];
      std::fill(columns.begin(), columns.end(), Column<T>{});
      for (std::int32_t t = s.start; t <= s.last; ++t) {
        for (std::int32_t x = 0; x < kThreads; ++x)
          phase1(sh, columns[x], frame, s, t, x);
        for (std::int32_t x = 0; x < kThreads; ++x)
          phase2(sh, frame, s, t, x);
        for (std::int32_t x = 0; x < kThreads; ++x)
          phase3(sh, columns[x], frame, s, t, x);
        for (std::int32_t x = 0; x < kThreads; ++x) {
          const Verdict d = phase4(sh, columns[x], frame, s, t, x);
          if (!d.signal)
            continue;
          SignalPixel pixel;
          pixel.index = static_cast<std::uint32_t>(
              static_cast<std::size_t>(t - 10) * width +
              static_cast<std::size_t>(s.c0 - kHalo + x));
          pixel.value = d.value;
          pixel.background = d.background;
          pixel.population = d.population;
          pixel.reserved = 0;
          out.push_back(pixel);
        }
      }
    }
  std::sort(out.begin(), out.end(),
            [](const SignalPixel &p, const SignalPixel &q) {
              return p.index < q.index;
            });
  return 0;
}

} // namespace mxi::dext_walk

#endif // MXI_DEXT_WALK_HH

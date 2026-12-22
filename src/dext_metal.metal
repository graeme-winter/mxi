// The extended dispersion signal calculation on an Apple GPU.
//
// A transcription of the three kernels in dext_cuda.cu, which are themselves a
// transcription of dext.cc. All three compute the same thing over the same
// windows, with the same masked-pixel rule and the same output contract, so a
// series can be run through any of them and the results diffed.
//
// SIXTEEN BIT ONLY, deliberately. dext.hh's traits give real_t<uint32_t> =
// double, and Metal has no double precision at all -- not slow, absent. A
// 32-bit path here would have to run the dispersion test in float, which is a
// different calculation from the one the CPU does, and it would disagree with
// it in a way that looks like a bug rather than a decision. The host side
// refuses 32-bit frames instead. So the traits are written out below as three
// typedefs rather than mirrored as templates: there is one instantiation, and
// a template with one instantiation is a comment that pretends to be code.
//
//   T  the pixel type      dext.hh: std::uint16_t
//   W  wide accumulator    dext.hh: accumulator_t<std::uint16_t> = std::uint32_t
//   R  the real type       dext.hh: real_t<std::uint16_t>        = float
//
// Compiled with -fno-fast-math, and using precise::sqrt below, because the
// point of this file is that it agrees with dext.cc bit for bit. Fast math is
// on by default in the Metal compiler and would quietly cost that.

#include <metal_stdlib>

using namespace metal;

typedef ushort T;
typedef uint W;
typedef float R;

constant T kMasked = T(0xfffe); // numeric_limits<T>::max() - 1, as dext.hh has it

// Must match signal_pixel.hh exactly: 4 + 4 + 4 + 2 + 2, four-byte aligned.
struct SignalPixel {
  uint index;       // row-major position in the frame
  uint value;       // the raw pixel
  float background; // the masked local mean at that pixel
  ushort population; // pixels that mean was averaged over
  ushort reserved;
};

static_assert(sizeof(SignalPixel) == 16, "SignalPixel must pack to 128 bits");

// stage2 is hard-wired to a 32 x 32 threadgroup: the tile it builds is the
// group plus a five-pixel halo on each side, which is the 11 x 11 window's
// reach, and the two are the same number. The host checks that the pipeline
// will actually take 1024 threads rather than assuming it.
constant int kGroup = 32;
constant int kTile = kGroup + 5 + 5;  // stage2's 11 x 11 reach
constant int kTile0 = kGroup + 3 + 3; // stage0's 7 x 7 reach

// ---------------------------------------------------------------------------
// First stage: the dispersion test over a 7 x 7 window, summed directly rather
// than through an integral image. Writes 1 where the window looks like signal,
// and 1 for a masked pixel so that the erode below cannot grow through it.
//
// There are two of these, as there are for stage2, differing only in how the
// window is summed:
//
//   dext_stage0_u16       the 49 pixels summed straight. What CUDA does.
//   dext_stage0_tile_u16  three summed-area tables in threadgroup memory.
//
// Selected at run time with MXI_GPU_STAGE0=direct or =tile. stage2's
// measurement is the reason this exists: the tile beat direct summing there by
// 1.76x, stage0 is half the frame's GPU time, and it is doing 49 loads a pixel.
//
// The window sum of p * p is accumulated in W and is deliberately not guarded
// against overflow, as in every other implementation: the data are sparse,
// values above about 1000 are rare, and what matters is that they all wrap the
// same way. They do, and not by luck. The summed-area identity holds in any
// commutative ring, Z / 2^32 included, so differencing a wrapped table gives
// exactly the same value as summing the window directly with the same wrapping.
// That is already why dext.cc, which differences a whole-frame table that has
// certainly wrapped, agrees with the direct sum here.
// ---------------------------------------------------------------------------

kernel void dext_stage0_u16(device const T *image_in [[buffer(0)]],
                            device T *mask_out [[buffer(1)]],
                            constant int &height [[buffer(2)]],
                            constant int &width [[buffer(3)]],
                            uint2 gid [[thread_position_in_grid]]) {
  const int knl = 3;
  const R sigma_b = R(6.0);
  const int i = int(gid.y);
  const int j = int(gid.x);
  if (i >= height || j >= width)
    return;
  const int k = i * width + j;

  W m_sum = 0;
  W i_sum = 0;
  W i2_sum = 0;
  for (int di = -knl; di <= knl; di++) {
    for (int dj = -knl; dj <= knl; dj++) {
      const int _i = i + di;
      const int _j = j + dj;
      if (_i >= 0 && _i < height && _j >= 0 && _j < width) {
        const T pixel = image_in[_i * width + _j];
        const W valid = pixel >= kMasked ? W(0) : W(1);
        const W p = valid * W(pixel);
        m_sum += valid;
        i_sum += p;
        i2_sum += p * p;
      }
    }
  }

  bool signal = false;
  if (m_sum >= 2) {
    // n * sum(i^2) - sum(i)^2 - (n - 1) * sum(i)
    //     > sigma_b * sum(i) * sqrt(2 * (n - 1))
    const R m = R(m_sum);
    const R s = R(i_sum);
    const R s2 = R(i2_sum);
    signal = (m * s2 - s * s - s * (m - R(1))) >
             (s * sigma_b * precise::sqrt(R(2) * (m - R(1))));
  }

  mask_out[k] = (signal || image_in[k] >= kMasked) ? T(1) : T(0);
}

// The tile variant. Three tables rather than stage2's two -- the dispersion
// test needs the count, the sum and the sum of squares -- so 38 x 38 x 4 x 3,
// which is 16.9 KB of the 32 KB an Apple threadgroup has. That is more than
// stage2's 14 KB and it may cost a resident threadgroup; if it does, the fix is
// to build the count and sum tables, hold their two window results in
// registers, barrier, and reuse the same memory for the squares. Measure before
// writing that: it costs an extra fill pass and a barrier to save 5.6 KB.
//
// No SIMD group operations here, unlike stage2, so the out-of-range threads may
// simply return -- but only after both barriers, which every thread has to
// reach.
// ---------------------------------------------------------------------------

kernel void dext_stage0_tile_u16(device const T *image_in [[buffer(0)]],
                                 device T *mask_out [[buffer(1)]],
                                 constant int &height [[buffer(2)]],
                                 constant int &width [[buffer(3)]],
                                 uint2 gid [[thread_position_in_grid]],
                                 uint2 tid [[thread_position_in_threadgroup]],
                                 uint2 group [[threadgroup_position_in_grid]],
                                 uint local [[thread_index_in_threadgroup]]) {
  const int knl = 3;
  const R sigma_b = R(6.0);
  const int i = int(gid.y);
  const int j = int(gid.x);
  const int n = int(local);
  const int N = kTile0;

  threadgroup W M[kTile0][kTile0];
  threadgroup W I[kTile0][kTile0];
  threadgroup W I2[kTile0][kTile0];

  // Rows first: each of the first N threads runs along one row of the halo.
  if (n < N) {
    W tm = 0;
    W ti = 0;
    W ti2 = 0;
    const int _i = n - knl + kGroup * int(group.y);
    for (int m = 0; m < N; m++) {
      const int _j = m - knl + kGroup * int(group.x);
      if (_i >= 0 && _j >= 0 && _i < height && _j < width) {
        const T pixel = image_in[_i * width + _j];
        const W valid = pixel >= kMasked ? W(0) : W(1);
        const W p = valid * W(pixel);
        tm += valid;
        ti += p;
        ti2 += p * p;
      }
      M[n][m] = tm;
      I[n][m] = ti;
      I2[n][m] = ti2;
    }
  }

  threadgroup_barrier(mem_flags::mem_threadgroup);

  // Then down the columns, which completes the tables.
  if (n < N) {
    W tm = 0;
    W ti = 0;
    W ti2 = 0;
    for (int m = 0; m < N; m++) {
      tm += M[m][n];
      ti += I[m][n];
      ti2 += I2[m][n];
      M[m][n] = tm;
      I[m][n] = ti;
      I2[m][n] = ti2;
    }
  }

  threadgroup_barrier(mem_flags::mem_threadgroup);

  // Safe here and not before: both barriers are behind us.
  if (i >= height || j >= width)
    return;
  const int k = i * width + j;

  const int j0 = int(tid.x) - 1;
  const int j1 = int(tid.x) + 2 * knl;
  const int i0 = int(tid.y) - 1;
  const int i1 = int(tid.y) + 2 * knl;

  W m_sum = M[i1][j1];
  W i_sum = I[i1][j1];
  W i2_sum = I2[i1][j1];

  if (i0 >= 0 && j0 >= 0) {
    m_sum += M[i0][j0] - M[i1][j0] - M[i0][j1];
    i_sum += I[i0][j0] - I[i1][j0] - I[i0][j1];
    i2_sum += I2[i0][j0] - I2[i1][j0] - I2[i0][j1];
  } else if (j0 >= 0) {
    m_sum -= M[i1][j0];
    i_sum -= I[i1][j0];
    i2_sum -= I2[i1][j0];
  } else if (i0 >= 0) {
    m_sum -= M[i0][j1];
    i_sum -= I[i0][j1];
    i2_sum -= I2[i0][j1];
  }

  bool signal = false;
  if (m_sum >= 2) {
    const R m = R(m_sum);
    const R s = R(i_sum);
    const R s2 = R(i2_sum);
    signal = (m * s2 - s * s - s * (m - R(1))) >
             (s * sigma_b * precise::sqrt(R(2) * (m - R(1))));
  }

  mask_out[k] = (signal || image_in[k] >= kMasked) ? T(1) : T(0);
}

// ---------------------------------------------------------------------------
// Second stage: erode the dispersion map, so that a pixel survives only if its
// whole 5 x 5 neighbourhood did.
// ---------------------------------------------------------------------------

kernel void dext_stage1_u16(device const T *image_in [[buffer(0)]],
                            device const T *mask_in [[buffer(1)]],
                            device T *mask_out [[buffer(2)]],
                            constant int &height [[buffer(3)]],
                            constant int &width [[buffer(4)]],
                            uint2 gid [[thread_position_in_grid]]) {
  const int knl = 2;
  const int i = int(gid.y);
  const int j = int(gid.x);
  if (i >= height || j >= width)
    return;

  const int k = i * width + j;
  if (image_in[k] >= kMasked) {
    mask_out[k] = T(1);
    return;
  }
  if (mask_in[k] == 0) {
    mask_out[k] = T(0);
    return;
  }

  for (int di = -knl; di <= knl; di++) {
    for (int dj = -knl; dj <= knl; dj++) {
      const int _i = i + di;
      const int _j = j + dj;
      if (_i >= 0 && _i < height && _j >= 0 && _j < width) {
        if (!mask_in[_i * width + _j]) {
          mask_out[k] = T(0);
          return;
        }
      }
    }
  }
  mask_out[k] = T(1);
}

// ---------------------------------------------------------------------------
// Third stage: the Poisson test against a local mean taken over an 11 x 11
// window, and then the emit.
//
// There are two of these, which compute exactly the same thing and differ only
// in how they get m_sum and i_sum for the window:
//
//   dext_stage2_u16         a summed-area table in threadgroup memory, over
//                           the group's tile plus its halo. What CUDA does.
//   dext_stage2_direct_u16  the 121 pixels summed straight, as stage0 does
//                           with its 49.
//
// Both are kept because which is faster is a question about the hardware and
// not about the algorithm, and on Apple silicon the answer is not the same as
// on NVIDIA. Pick between them at run time with MXI_GPU_STAGE2=tile or
// =direct; the host reports which it used. Neither may drift from the other:
// tests/test_dext_gpu.cc runs both and requires them identical.
//
// Everything after the window sums is shared, in emit_signal below, so that a
// change to the test or to the emit cannot land in one variant and not the
// other.
// ---------------------------------------------------------------------------

// The Poisson test and the compacted write. Called with the window already
// summed, however that was done.
//
// `in_range` rather than an early return in the caller: every thread in the
// SIMD group has to reach the prefix sum, and a thread that has returned does
// not take part in it -- the result would be silently wrong rather than a clean
// failure. This is the same rule __ballot_sync imposes on the CUDA version.
static void emit_signal(device const T *image_in, device const T *mask_in,
                        device SignalPixel *out, device atomic_uint *counter,
                        uint capacity, int k, bool in_range, W m_sum, W i_sum,
                        uint lane) {
  const R sigma_s = R(3.0);

  bool signal = false;
  T p = T(0);
  R mean = R(0);

  if (in_range) {
    p = image_in[k] >= kMasked ? T(0) : image_in[k];
    if (p > 0 && mask_in[k]) {
      mean = m_sum >= 2 ? R(i_sum) / R(m_sum) : R(0);
      signal = R(p) >= (mean + sigma_s * precise::sqrt(mean));
    }
  }

  // One atomic per SIMD group rather than one per pixel. CUDA does this with
  // __ballot_sync and __popc; the prefix sum says the same thing in one call
  // and does not assume the group is 32 wide, which is worth having even where
  // it is, because the assumption would be silent if it ever stopped holding.
  const uint want = signal ? 1u : 0u;
  const uint rank = simd_prefix_exclusive_sum(want);
  const uint total = simd_sum(want);

  uint base = 0;
  if (lane == 0 && total != 0u)
    base = atomic_fetch_add_explicit(counter, total, memory_order_relaxed);
  base = simd_broadcast_first(base);

  // Past the end is dropped rather than written. The counter still counts it,
  // so the host sees the overflow and refuses the frame instead of analysing a
  // truncated list.
  if (signal && base + rank < capacity) {
    SignalPixel pixel;
    pixel.index = uint(k);
    pixel.value = uint(p);
    pixel.background = float(mean);
    pixel.population = ushort(m_sum);
    pixel.reserved = 0;
    out[base + rank] = pixel;
  }
}

// ---------------------------------------------------------------------------
// The summed-area variant. Two 42 x 42 tables of W, so 14 KB, against the
// 32 KB an Apple threadgroup may have.
//
// Only 42 of the 1024 threads fill the tables, in two serial passes of 42, and
// the other 982 wait at the barrier for both. That is the cost this variant
// pays for its 2-loads-per-pixel window, and it is why the direct one below is
// worth having: 84 serial steps at 4% occupancy against 121 steps at 100%.
//
// The tile is indexed in threadgroup coordinates: row t is global row
// (threadgroup origin + t - 5), so a thread at threadgroup row ty reads the
// window it wants at t = ty - 1 and t = ty + 10, which is global i - 6 and
// i + 5 -- the same i0 and i1 dext.cc computes with knl = 5. Rows and columns
// off the frame contribute nothing while the running sum carries on, which
// gives the same clamped total dext.cc gets from pinning its lookup to ny - 1.
// ---------------------------------------------------------------------------

kernel void dext_stage2_u16(device const T *image_in [[buffer(0)]],
                            device const T *mask_in [[buffer(1)]],
                            device SignalPixel *out [[buffer(2)]],
                            device atomic_uint *counter [[buffer(3)]],
                            constant uint &capacity [[buffer(4)]],
                            constant int &height [[buffer(5)]],
                            constant int &width [[buffer(6)]],
                            uint2 gid [[thread_position_in_grid]],
                            uint2 tid [[thread_position_in_threadgroup]],
                            uint2 group [[threadgroup_position_in_grid]],
                            uint local [[thread_index_in_threadgroup]],
                            uint lane [[thread_index_in_simdgroup]]) {
  const int knl = 5;
  const int i = int(gid.y);
  const int j = int(gid.x);
  const int k = i * width + j;
  const int n = int(local);
  const int N = kTile;

  threadgroup W M[kTile][kTile];
  threadgroup W I[kTile][kTile];

  // Rows first: each of the first N threads runs along one row of the halo,
  // accumulating as it goes.
  if (n < N) {
    W tm = 0;
    W ti = 0;
    const int _i = n - knl + kGroup * int(group.y);
    for (int m = 0; m < N; m++) {
      const int _j = m - knl + kGroup * int(group.x);
      if (_i >= 0 && _j >= 0 && _i < height && _j < width) {
        const int _k = _i * width + _j;
        const T pixel = image_in[_k];
        const W valid = (pixel >= kMasked) || mask_in[_k] ? W(0) : W(1);
        tm += valid;
        ti += valid * W(pixel);
      }
      M[n][m] = tm;
      I[n][m] = ti;
    }
  }

  threadgroup_barrier(mem_flags::mem_threadgroup);

  // Then down the columns, which completes the summed-area table.
  if (n < N) {
    W tm = 0;
    W ti = 0;
    for (int m = 0; m < N; m++) {
      tm += M[m][n];
      ti += I[m][n];
      M[m][n] = tm;
      I[m][n] = ti;
    }
  }

  threadgroup_barrier(mem_flags::mem_threadgroup);

  const bool in_range = i < height && j < width;

  const int j0 = int(tid.x) - 1;
  const int j1 = int(tid.x) + 2 * knl;
  const int i0 = int(tid.y) - 1;
  const int i1 = int(tid.y) + 2 * knl;

  W m_sum = M[i1][j1];
  W i_sum = I[i1][j1];

  if (i0 >= 0 && j0 >= 0) {
    m_sum += M[i0][j0] - M[i1][j0] - M[i0][j1];
    i_sum += I[i0][j0] - I[i1][j0] - I[i0][j1];
  } else if (j0 >= 0) {
    m_sum -= M[i1][j0];
    i_sum -= I[i1][j0];
  } else if (i0 >= 0) {
    m_sum -= M[i0][j1];
    i_sum -= I[i0][j1];
  }

  emit_signal(image_in, mask_in, out, counter, capacity, k, in_range, m_sum,
              i_sum, lane);
}

// ---------------------------------------------------------------------------
// The direct variant. No threadgroup memory, no barrier, and every thread does
// its own 11 x 11 window, which is 121 loads of the frame and 121 of the mask
// against the table's two apiece.
//
// That sounds worse and may well not be. The table's loads are cheap but its
// fill is done by 42 threads while 982 wait, twice; this does eleven times the
// load traffic but does all of it in parallel, and the traffic lands in cache
// that the neighbouring threads of the group are hitting anyway -- the windows
// of adjacent pixels overlap in 110 of their 121 pixels. Dropping the 14 KB
// also lifts whatever occupancy limit that tile was imposing.
//
// The window is the same one: centred, clipped at the frame edge rather than
// wrapped, and masked and eroded pixels excluded, which is what the table's
// clamped lookups and its `valid` amount to.
// ---------------------------------------------------------------------------

kernel void dext_stage2_direct_u16(device const T *image_in [[buffer(0)]],
                                   device const T *mask_in [[buffer(1)]],
                                   device SignalPixel *out [[buffer(2)]],
                                   device atomic_uint *counter [[buffer(3)]],
                                   constant uint &capacity [[buffer(4)]],
                                   constant int &height [[buffer(5)]],
                                   constant int &width [[buffer(6)]],
                                   uint2 gid [[thread_position_in_grid]],
                                   uint lane [[thread_index_in_simdgroup]]) {
  const int knl = 5;
  const int i = int(gid.y);
  const int j = int(gid.x);
  const int k = i * width + j;

  // Not a return, for the reason emit_signal documents.
  const bool in_range = i < height && j < width;

  W m_sum = 0;
  W i_sum = 0;

  if (in_range) {
    // Clipped once per axis instead of tested once per pixel: the bounds do not
    // depend on the inner index, and 121 branches a thread is worth removing.
    const int i_from = max(i - knl, 0);
    const int i_to = min(i + knl, height - 1);
    const int j_from = max(j - knl, 0);
    const int j_to = min(j + knl, width - 1);

    for (int _i = i_from; _i <= i_to; _i++) {
      const int row = _i * width;
      for (int _j = j_from; _j <= j_to; _j++) {
        const int _k = row + _j;
        const T pixel = image_in[_k];
        const W valid = (pixel >= kMasked) || mask_in[_k] ? W(0) : W(1);
        m_sum += valid;
        i_sum += valid * W(pixel);
      }
    }
  }

  emit_signal(image_in, mask_in, out, counter, capacity, k, in_range, m_sum,
              i_sum, lane);
}

// ---------------------------------------------------------------------------
// The threshold a row at a time (the default; MXI_GPU_WALK=0 for the three): dext_walk.hh's kernel, which
// has the reasons, transcribed phase for phase, as dext_cuda.cu's three kernels
// are above. dext_walk.hh's phases are the ones test_dext_walk runs on the CPU
// against dext(); this is checked against the CPU by ctest -R dext_gpu.
//
// One threadgroup a strip of kWalkOut columns of output by kWalkRows rows, one
// thread a column of it and of kWalkHalo halo columns either side, walking
// down with its windows' column sums in registers: stage 0's count, sum and
// sum of squares over 7 rows, stage 2's background count and sum over 11. The
// row's windows are added from threadgroup memory; the erosion is two bit
// histories. The tests are written as in the kernels above, which agree with
// dext.cc bit for bit under -fno-fast-math.
// ---------------------------------------------------------------------------

constant int kWalkHalo = 10;    // 3 + 2 + 5: the windows, nested
constant int kWalkThreads = 128;
constant int kWalkOut = kWalkThreads - 2 * kWalkHalo;
constant int kWalkRows = 128;

kernel void dext_walk_u16(device const T *image_in [[buffer(0)]],
                          device SignalPixel *out [[buffer(1)]],
                          device atomic_uint *counter [[buffer(2)]],
                          constant uint &capacity [[buffer(3)]],
                          constant int &height [[buffer(4)]],
                          constant int &width [[buffer(5)]],
                          uint2 group [[threadgroup_position_in_grid]],
                          uint2 tid [[thread_position_in_threadgroup]],
                          uint lane [[thread_index_in_simdgroup]]) {
  const R sigma_b = R(6.0);
  const R sigma_s = R(3.0);

  // A row's column sums, published for the window along the row, and stage
  // 0's answer for the erosion's.
  threadgroup W row_m[kWalkThreads];
  threadgroup W row_i[kWalkThreads];
  threadgroup W row_i2[kWalkThreads];
  threadgroup uchar row_signal[kWalkThreads];
  threadgroup W row_bm[kWalkThreads];
  threadgroup W row_bi[kWalkThreads];

  const int x = int(tid.x);
  const int c0 = int(group.x) * kWalkOut;
  const int r0 = int(group.y) * kWalkRows;
  const int r1 = min(r0 + kWalkRows, height);
  // The rows walked and where each stage runs: stage 0 at a = t - 3, stage 1
  // at b = t - 5, stage 2 at c = t - 10, each over the rows the next needs.
  const int start = max(0, r0 - kWalkHalo);
  const int a_lo = max(0, r0 - 7);
  const int a_hi = min(height, r1 + 7);
  const int b_lo = max(0, r0 - 5);
  const int b_hi = min(height, r1 + 5);
  const int last = r1 - 1 + kWalkHalo;
  // The thread's column; one outside the frame reads as masked.
  const int j = c0 - kWalkHalo + x;
  const bool inside = j >= 0 && j < width;

  W m = 0;
  W i = 0;
  W i2 = 0;
  W bm = 0;
  W bi = 0;
  // The last five rows' 5-wide ANDs, newest in bit 0; a row outside the frame
  // or not walked passes. The last twelve rows' eroded mask: row b in bit 0,
  // row c in bit 5, the row c - 6 leaving stage 2's window in bit 11.
  uint across_history = 0x1fu;
  uint eroded_history = 0u;

  for (int t = start; t <= last; t++) {
    const int a = t - 3;
    const int b = t - 5;
    const int c = t - 10;
    const bool stage0 = a >= a_lo && a < a_hi;
    const bool stage2 = c >= r0 && c < r1;

    // Phase 1: row t into stage 0's column sums, row a - 4 out.
    if (t < height) {
      const T pixel = inside ? image_in[t * width + j] : kMasked;
      const W valid = pixel >= kMasked ? W(0) : W(1);
      const W p = valid * W(pixel);
      m += valid;
      i += p;
      i2 += p * p;
    }
    if (stage0 && a - 4 >= start) {
      const T pixel = inside ? image_in[(a - 4) * width + j] : kMasked;
      const W valid = pixel >= kMasked ? W(0) : W(1);
      const W p = valid * W(pixel);
      m -= valid;
      i -= p;
      i2 -= p * p;
    }
    row_m[x] = m;
    row_i[x] = i;
    row_i2[x] = i2;
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Phase 2: stage 0 at row a, the 7-wide window along the row.
    if (stage0 && x >= 3 && x < kWalkThreads - 3) {
      W m_sum = 0;
      W i_sum = 0;
      W i2_sum = 0;
      for (int d = -3; d <= 3; d++) {
        m_sum += row_m[x + d];
        i_sum += row_i[x + d];
        i2_sum += row_i2[x + d];
      }
      bool signal = false;
      if (m_sum >= 2) {
        const R mm = R(m_sum);
        const R s = R(i_sum);
        const R s2 = R(i2_sum);
        signal = (mm * s2 - s * s - s * (mm - R(1))) >
                 (s * sigma_b * precise::sqrt(R(2) * (mm - R(1))));
      }
      const T pixel = inside ? image_in[a * width + j] : kMasked;
      row_signal[x] = (signal || pixel >= kMasked) ? uchar(1) : uchar(0);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Phase 3: row a's AND across into the history; stage 1 at row b, and row
    // b into stage 2's background sums; at stage 2's row c, row c - 6 out.
    uint across = 1u;
    if (stage0 && x >= 2 && x < kWalkThreads - 2)
      across = (row_signal[x - 2] & row_signal[x - 1] & row_signal[x] &
                row_signal[x + 1] & row_signal[x + 2])
                   ? 1u
                   : 0u;
    across_history = ((across_history << 1) | across) & 0x1fu;
    if (b >= b_lo && b < b_hi) {
      const T pixel = inside ? image_in[b * width + j] : kMasked;
      const bool eroded = pixel >= kMasked || across_history == 0x1fu;
      eroded_history = ((eroded_history << 1) | (eroded ? 1u : 0u)) & 0xfffu;
      const W valid = (pixel < kMasked && !eroded) ? W(1) : W(0);
      bm += valid;
      bi += valid * W(pixel);
    } else {
      eroded_history = (eroded_history << 1) & 0xfffu;
    }
    if (stage2 && c - 6 >= b_lo) {
      const T pixel = inside ? image_in[(c - 6) * width + j] : kMasked;
      const bool eroded = ((eroded_history >> 11) & 1u) != 0u;
      const W valid = (pixel < kMasked && !eroded) ? W(1) : W(0);
      bm -= valid;
      bi -= valid * W(pixel);
    }
    row_bm[x] = bm;
    row_bi[x] = bi;
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // The same for the whole threadgroup, so every thread of every SIMD group
    // reaches the prefix sum below or none does. Phase 4 reads row_bm and
    // row_bi; the next row writes them only after its first two barriers.
    if (!stage2)
      continue;

    // Phase 4: stage 2 at row c, where a counting pixel survived the erosion.
    bool signal = false;
    T p = T(0);
    R mean = R(0);
    W m_sum = 0;
    if (x >= kWalkHalo && x < kWalkHalo + kWalkOut && j < width) {
      const T pixel = image_in[c * width + j];
      p = pixel >= kMasked ? T(0) : pixel;
      if (p > 0 && ((eroded_history >> 5) & 1u) != 0u) {
        W i_sum = 0;
        for (int d = -5; d <= 5; d++) {
          m_sum += row_bm[x + d];
          i_sum += row_bi[x + d];
        }
        mean = m_sum >= 2 ? R(i_sum) / R(m_sum) : R(0);
        signal = R(p) >= (mean + sigma_s * precise::sqrt(mean));
      }
    }

    // The compacted write, as emit_signal has it.
    const uint want = signal ? 1u : 0u;
    const uint rank = simd_prefix_exclusive_sum(want);
    const uint total = simd_sum(want);
    uint base = 0;
    if (lane == 0 && total != 0u)
      base = atomic_fetch_add_explicit(counter, total, memory_order_relaxed);
    base = simd_broadcast_first(base);
    if (signal && base + rank < capacity) {
      SignalPixel pixel;
      pixel.index = uint(c * width + j);
      pixel.value = uint(p);
      pixel.background = float(mean);
      pixel.population = ushort(m_sum);
      pixel.reserved = 0;
      out[base + rank] = pixel;
    }
  }
}

// ---------------------------------------------------------------------------
// A bitshuffle+LZ4 chunk decoded on the GPU: bslz4_device.hh's decoder, which
// has the reasons, transcribed. One SIMD group a bitshuffle block: its
// compressed bytes copied into threadgroup memory by every lane at once, its
// LZ4 parsed from there -- a chain of dependent reads, too slow from device
// memory -- into threadgroup memory again, and the bit transpose undone from
// there into the frame. A block compressed less than twice will not fit the
// stage and is declined (failed[1]): the frame is then the CPU's.
// The group parses each sequence together, every lane reading the same bytes,
// and copies apart; a back-reference that overlaps what it writes is copied in
// pieces no longer than its offset, so no lane reads what another writes.
// bench_bslz4_gpu checks every frame against decompress::image().
// ---------------------------------------------------------------------------

constant uint kDecodeGroups = 2;      // SIMD groups a threadgroup
constant uint kDecodeBytes = 8192;    // the largest block: bitshuffle's default
constant uint kDecodeStage = 4096;    // the most compressed bytes staged

kernel void bslz4_decode(device const uchar *chunk [[buffer(0)]],
                         constant uint &chunk_size [[buffer(1)]],
                         device const uint *offsets [[buffer(2)]],
                         constant uint &blocks [[buffer(3)]],
                         constant uint &block_elements [[buffer(4)]],
                         constant uint &last_elements [[buffer(5)]],
                         constant uint &element [[buffer(6)]],
                         device uchar *frame [[buffer(7)]],
                         device atomic_uint *failed [[buffer(8)]], // corrupt,
                                                                   // declined
                         uint group [[threadgroup_position_in_grid]],
                         uint simd [[simdgroup_index_in_threadgroup]],
                         uint lane [[thread_index_in_simdgroup]],
                         uint lanes [[threads_per_simdgroup]]) {
  threadgroup uchar scratch[kDecodeGroups][kDecodeBytes];
  threadgroup uchar stage[kDecodeGroups][kDecodeStage];

  // The same for the whole SIMD group, which leaves together; nothing below
  // waits on the other group.
  const uint b = group * kDecodeGroups + simd;
  if (b >= blocks)
    return;
  const uint elements = b + 1 == blocks ? last_elements : block_elements;
  const uint bytes = elements * element;
  bool good = bytes <= kDecodeBytes && offsets[b] + 4 <= chunk_size;

  uint n = 0;
  if (good) {
    device const uchar *p = chunk + offsets[b];
    n = (uint(p[0]) << 24) | (uint(p[1]) << 16) | (uint(p[2]) << 8) | uint(p[3]);
    good = n <= chunk_size - offsets[b] - 4;
    if (good && n > kDecodeStage) {
      if (lane == 0)
        atomic_fetch_add_explicit(&failed[1], 1u, memory_order_relaxed);
      return;
    }
    if (good)
      for (uint k = lane; k < n; k += lanes)
        stage[simd][k] = p[4 + k];
  }
  simdgroup_barrier(mem_flags::mem_threadgroup);

  // LZ4: literals, then a back-reference, until the input ends.
  uint ip = 0;
  uint op = 0;
  while (good && ip < n) {
    const uint token = stage[simd][ip++];
    uint literals = token >> 4;
    if (literals == 15) {
      uint more = 255;
      while (good && more == 255) {
        if (ip >= n) {
          good = false;
          break;
        }
        more = stage[simd][ip++];
        literals += more;
      }
    }
    if (!good || literals > n - ip || literals > bytes - op) {
      good = false;
      break;
    }
    for (uint k = lane; k < literals; k += lanes)
      scratch[simd][op + k] = stage[simd][ip + k];
    ip += literals;
    op += literals;
    if (ip == n)
      break; // the last sequence is literals only
    if (n - ip < 2) {
      good = false;
      break;
    }
    const uint offset = uint(stage[simd][ip]) | (uint(stage[simd][ip + 1]) << 8);
    ip += 2;
    if (offset == 0 || offset > op) {
      good = false;
      break;
    }
    uint length = (token & 15u) + 4;
    if ((token & 15u) == 15u) {
      uint more = 255;
      while (good && more == 255) {
        if (ip >= n) {
          good = false;
          break;
        }
        more = stage[simd][ip++];
        length += more;
      }
    }
    if (!good || length > bytes - op) {
      good = false;
      break;
    }
    // The literals just written may be what the match reads.
    simdgroup_barrier(mem_flags::mem_threadgroup);
    const uint piece = offset < lanes ? offset : lanes;
    for (uint done = 0; done < length; done += piece) {
      const uint count = length - done < piece ? length - done : piece;
      const uint to = op + done;
      for (uint k = lane; k < count; k += lanes)
        scratch[simd][to + k] = scratch[simd][to + k - offset];
      simdgroup_barrier(mem_flags::mem_threadgroup);
    }
    op += length;
  }
  simdgroup_barrier(mem_flags::mem_threadgroup);
  if (!good || op != bytes) {
    if (lane == 0)
      atomic_fetch_add_explicit(&failed[0], 1u, memory_order_relaxed);
    return;
  }

  // The transpose undone: bit j of element e is bit e % 8 of byte e / 8 of
  // the j-th row of elements / 8 bytes; a lane takes eight elements at a time.
  const uint stride = elements / 8;
  device uchar *const at = frame + b * block_elements * element;
  for (uint q = lane; q < stride; q += lanes) {
    uint value[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (uint jj = 0; jj < 8 * element; jj++) {
      const uint byte = scratch[simd][jj * stride + q];
      for (uint r = 0; r < 8; r++)
        value[r] |= ((byte >> r) & 1u) << jj;
    }
    for (uint r = 0; r < 8; r++)
      for (uint e = 0; e < element; e++)
        at[(8 * q + r) * element + e] = uchar(value[r] >> (8 * e));
  }
}

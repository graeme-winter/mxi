// Profile fitting on a CUDA device, in single precision: the steps of
// fit_device.hh spread over a block of threads a box. fit_device.hh says what
// each step is and how it departs from the CPU's double-precision fit, and
// fit_batch_emulated() runs the same steps in order on the CPU, which is how
// their arithmetic is tested without a device.
//
// A block of 128 threads a box: the corners of its pixels in parallel; then a
// z-slice at a time, one thread the slice's plane weights, all of them its
// blended reference into shared memory, each its pixels' values; then the
// least squares, each of its sums a block reduction. A pixel's cells are worked
// out again for every slice rather than kept: that is arithmetic, which a
// device has, where keeping them is memory, which it has less of.

#include "cuda_device.hh"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#include <cuda_runtime.h>

#include "fit_device.hh"
#include "output.hh"

namespace mxi::fitdev {

namespace {

constexpr std::int32_t kThreads = 128;
// Every slice's blended reference at once, in shared memory, when it fits: 6144
// floats, 24 KB.
constexpr std::int32_t kBlend = 6144;

__device__ float block_sum(float value, float *scratch) {
  const std::int32_t t = static_cast<std::int32_t>(threadIdx.x);
  scratch[t] = value;
  __syncthreads();
  for (std::int32_t stride = kThreads / 2; stride > 0; stride /= 2) {
    if (t < stride)
      scratch[t] += scratch[t + stride];
    __syncthreads();
  }
  const float total = scratch[0];
  __syncthreads();
  return total;
}

__global__ void fit_kernel(Setup setup, const PanelF *panels,
                           const ModuleF *modules, const BoxF *boxes,
                           std::int32_t n_boxes, const float *data,
                           const std::uint8_t *mask, const float *reference,
                           float *corners, float *profile_all, FitF *out) {
  const std::int32_t b = static_cast<std::int32_t>(blockIdx.x);
  if (b >= n_boxes)
    return;
  const std::int32_t t = static_cast<std::int32_t>(threadIdx.x);
  __shared__ FrameF frame;
  __shared__ std::int32_t planes;
  __shared__ std::int32_t js[kMaxSide];
  __shared__ float ws[kMaxSide];
  __shared__ float slice[kMaxSide * kMaxSide];
  __shared__ float scratch[kThreads];
  __shared__ float blend[kBlend];
  const BoxF box = boxes[b];
  if (t == 0)
    frame = frame_of(setup, box.s1);
  __syncthreads();
  if (!frame.valid) {
    if (t == 0)
      out[b] = FitF{};
    return;
  }
  const PanelF p = panels[box.panel];
  const std::int32_t cw = box.nx + 1, cn = cw * (box.ny + 1);
  float *c1 = corners + box.corners_at, *c2 = c1 + cn;
  for (std::int32_t n = t; n < cn; n += kThreads)
    corner(frame, p, modules, box, n % cw, n / cw, c1, c2);
  __syncthreads();
  const float share = 1.0f / static_cast<float>(setup.sub * setup.sub);
  const std::int32_t pixels = box.nx * box.ny,
                     slice_size = setup.side * setup.side;
  const float *ref = reference + box.reference_at;
  float *profile = profile_all + box.voxels_at;
  if (box.nz * slice_size <= kBlend) {
    // Every slice's blended reference at once, each element with its own
    // slice's plane weights, and then each pixel's cells found once and walked
    // down all its slices: the same sums in the same order, the same values.
    for (std::int32_t e = t; e < box.nz * slice_size; e += kThreads) {
      const std::int32_t z = e / slice_size, q = e % slice_size;
      std::int32_t my_js[kMaxSide];
      float my_ws[kMaxSide];
      const std::int32_t np = plane_weights(setup, frame, box, z, my_js, my_ws);
      blend[e] = np > 0 ? blended(setup, ref, my_js, my_ws, np, q) : 0.0f;
    }
    __syncthreads();
    for (std::int32_t k = t; k < pixels; k += kThreads) {
      std::uint16_t ids[kMaxSub * kMaxSub], counts[kMaxSub * kMaxSub];
      const std::int32_t found =
          pixel_cells(setup, box, c1, c2, k % box.nx, k / box.nx, ids, counts);
      for (std::int32_t z = 0; z < box.nz; ++z)
        profile[z * pixels + k] =
            pixel_value(ids, counts, found, blend + z * slice_size, share);
    }
    __syncthreads();
  } else {
    for (std::int32_t z = 0; z < box.nz; ++z) {
      if (t == 0)
        planes = plane_weights(setup, frame, box, z, js, ws);
      __syncthreads();
      if (planes > 0)
        for (std::int32_t q = t; q < slice_size; q += kThreads)
          slice[q] = blended(setup, ref, js, ws, planes, q);
      __syncthreads();
      for (std::int32_t k = t; k < pixels; k += kThreads) {
        float value = 0.0f;
        if (planes > 0) {
          std::uint16_t ids[kMaxSub * kMaxSub], counts[kMaxSub * kMaxSub];
          const std::int32_t found = pixel_cells(setup, box, c1, c2, k % box.nx,
                                                 k / box.nx, ids, counts);
          value = pixel_value(ids, counts, found, slice, share);
        }
        profile[z * pixels + k] = value;
      }
      __syncthreads();
    }
  }
  const std::int32_t voxels = pixels * box.nz;
  const float *d = data + box.voxels_at;
  const std::uint8_t *m = mask + box.voxels_at;
  const float bg = box.background;
  float mine_sum = 0.0f, mine_seen = 0.0f, mine_scale = 0.0f;
  for (std::int32_t i = t; i < voxels; i += kThreads) {
    if ((m[i] & kForeground) == 0)
      continue;
    mine_sum += profile[i];
    if (m[i] & kValid) {
      mine_seen += profile[i];
      mine_scale += d[i] - bg;
    }
  }
  const float profile_sum = block_sum(mine_sum, scratch);
  const float seen = block_sum(mine_seen, scratch);
  float scale = block_sum(mine_scale, scratch);
  if (!(profile_sum > 0.0f) || !(seen > 0.0f)) {
    if (t == 0)
      out[b] = FitF{};
    return;
  }
  scale /= profile_sum;
  float variance = 0.0f;
  float weight = 0.0f, weight2 = 0.0f; // the last round's sum(p/v), sum(p^2/v)
  std::int32_t iterations = 0;
  const std::int32_t rounds = setup.iterations > 1 ? setup.iterations : 1;
  for (std::int32_t round = 0; round < rounds; ++round) {
    float num = 0.0f, den = 0.0f, wt = 0.0f, sw = 0.0f;
    for (std::int32_t i = t; i < voxels; i += kThreads) {
      if (!(m[i] & kForeground) || !(m[i] & kValid))
        continue;
      const float expected = bg + (scale > 0.0f ? scale : 0.0f) * profile[i];
      const float v =
          setup.gain * (expected > kLeastVariance ? expected : kLeastVariance);
      const float k =
          1.0f /
          (setup.gain * (expected > kWeightFloor ? expected : kWeightFloor));
      const float p = profile[i];
      num += p * (d[i] - bg) * k;
      den += p * p * k;
      wt += p * k;
      sw += p * p * k * k * v;
    }
    const float numerator = block_sum(num, scratch),
                denominator = block_sum(den, scratch),
                weighted = block_sum(wt, scratch),
                sandwich = block_sum(sw, scratch);
    if (!(denominator > 0.0f)) {
      if (t == 0)
        out[b] = FitF{};
      return;
    }
    scale = numerator / denominator;
    variance = sandwich / (denominator * denominator);
    weight = weighted;
    weight2 = denominator;
    iterations = round + 1;
  }
  float fg = 0.0f, bgp = 0.0f, n = 0.0f, sp = 0.0f, sd = 0.0f, spp = 0.0f,
        sdd = 0.0f, spd = 0.0f;
  for (std::int32_t i = t; i < voxels; i += kThreads) {
    if ((m[i] & kValid) == 0)
      continue;
    if (m[i] & kForeground) {
      fg += 1.0f;
      const float a = profile[i], x = d[i] - bg;
      n += 1.0f;
      sp += a;
      sd += x;
      spp += a * a;
      sdd += x * x;
      spd += a * x;
    } else if (m[i] & kBackground) {
      bgp += 1.0f;
    }
  }
  const float foreground = block_sum(fg, scratch),
              background_pixels = block_sum(bgp, scratch);
  const float N = block_sum(n, scratch), SP = block_sum(sp, scratch),
              SD = block_sum(sd, scratch);
  const float SPP = block_sum(spp, scratch), SDD = block_sum(sdd, scratch),
              SPD = block_sum(spd, scratch);
  if (t == 0) {
    FitF f;
    f.measured = seen / profile_sum;
    f.iterations = iterations;
    f.intensity = scale * profile_sum;
    f.variance = variance * profile_sum * profile_sum;
    // The background's error carried through the fit's weights, as
    // fit_on_pixels: profile_sum sum(p/v) / sum(p^2/v).
    if (background_pixels > 0.0f && foreground > 0.0f && weight2 > 0.0f) {
      const float carried = profile_sum * weight / weight2;
      f.variance += setup.gain * bg / background_pixels * carried * carried;
    }
    // With no signal: weights b alone, as fit_on_pixels.
    f.variance_background = 0.0f;
    if (SPP > 0.0f) {
      const float b0 = bg > kLeastVariance ? bg : kLeastVariance;
      f.variance_background = setup.gain * b0 * profile_sum * profile_sum / SPP;
      if (background_pixels > 0.0f) {
        const float carried = profile_sum * SP / SPP;
        f.variance_background +=
            setup.gain * bg / background_pixels * carried * carried;
      }
    }
    if (N > 1.0f) {
      const float cov = SPD / N - (SP / N) * (SD / N);
      const float va = SPP / N - (SP / N) * (SP / N),
                  vb = SDD / N - (SD / N) * (SD / N);
      if (va > 0.0f && vb > 0.0f)
        f.correlation = cov / sqrtf(va * vb);
    }
    f.valid = 1;
    out[b] = f;
  }
}

//: How much a buffer grows to: half as much again as it had, or what is
//: asked if more. Grown to exactly what each batch asked, a buffer was made
//: again whenever a batch was larger than any before -- batches of 4096 boxes
//: vary, so again and again -- and each time cudaMallocHost locked every page
//: of a few hundred megabytes, or cudaFree waited for the whole device: on a
//: Ryzen 9950X with an RTX 4060, ferritin's packing 18.8 s, against 2.7 on an
//: M4 Max (Graeme, 13 November). Geometric growth makes it a handful of times
//: a run; where the larger size will not fit, the size asked, as before.
std::size_t grown(std::size_t had, std::size_t asked) {
  return std::max(asked, had + had / 2);
}

//: Page-locked host memory, which the device reads at the link's full speed,
//: kept and grown as a Buffer is. A copy from ordinary memory is staged by the
//: driver through its own pinned buffers, in pieces, well below that.
struct Pinned {
  void *p = nullptr;
  std::size_t size = 0;
  bool reserve(std::size_t bytes) {
    if (bytes <= size)
      return true;
    if (p)
      cudaFreeHost(p);
    p = nullptr;
    const std::size_t want = grown(size, bytes > 0 ? bytes : 1);
    size = 0;
    if (cudaMallocHost(&p, want) == cudaSuccess) {
      size = want;
      return true;
    }
    cudaGetLastError(); // the failed allocation's error, not the next call's
    if (want > bytes &&
        cudaMallocHost(&p, bytes > 0 ? bytes : 1) == cudaSuccess) {
      size = bytes;
      return true;
    }
    p = nullptr;
    return false;
  }
};

struct Buffer {
  void *p = nullptr;
  std::size_t size = 0;
  bool reserve(std::size_t bytes) {
    if (bytes <= size)
      return true;
    if (p)
      cudaFree(p);
    p = nullptr;
    const std::size_t want = grown(size, bytes > 0 ? bytes : 1);
    size = 0;
    if (cudaMalloc(&p, want) == cudaSuccess) {
      size = want;
      return true;
    }
    cudaGetLastError(); // the failed allocation's error, not the next call's
    if (want > bytes && cudaMalloc(&p, bytes > 0 ? bytes : 1) == cudaSuccess) {
      size = bytes;
      return true;
    }
    p = nullptr;
    return false;
  }
};

bool ok(cudaError_t e, const char *what) {
  if (e == cudaSuccess)
    return true;
  mxi::eprint("CUDA profile fitting: %s: %s\n", what, cudaGetErrorString(e));
  return false;
}

} // namespace

namespace {

//: One batch in flight: its own staging, device memory, stream and clock, so
//: that one batch can fit while the next is packed and copied.
struct Slot {
  Pinned h_data, h_mask, h_reference, h_out;
  Buffer d_panels, d_modules, d_boxes, d_data, d_mask, d_reference, d_corners,
      d_profile, d_out;
  cudaStream_t stream = nullptr;
  cudaEvent_t marks[4] = {nullptr, nullptr, nullptr, nullptr};
  std::int32_t n_boxes = 0;
  bool busy = false;
  bool make() {
    if (stream != nullptr)
      return true;
    if (cudaStreamCreate(&stream) != cudaSuccess)
      return false;
    for (cudaEvent_t &e : marks)
      if (cudaEventCreate(&e) != cudaSuccess)
        return false;
    return true;
  }
};

constexpr std::int32_t kSlots = 2; // fit_batch.hh's kFitSlots
Slot g_slots[kSlots];
// The device's own clock around the upload, the kernel and the download,
// summed across batches.
double g_seconds[3] = {0.0, 0.0, 0.0};

} // namespace

bool fit_cuda_destination(std::int32_t slot_index, std::size_t voxels,
                          std::size_t reference_floats, float **data,
                          std::uint8_t **mask, float **reference) {
  Slot &s = g_slots[slot_index % kSlots];
  if (s.busy || !s.make() || !s.h_data.reserve(sizeof(float) * voxels) ||
      !s.h_mask.reserve(voxels) ||
      !s.h_reference.reserve(sizeof(float) * reference_floats))
    return false;
  *data = static_cast<float *>(s.h_data.p);
  *mask = static_cast<std::uint8_t *>(s.h_mask.p);
  *reference = static_cast<float *>(s.h_reference.p);
  return true;
}

bool fit_cuda_submit(std::int32_t slot_index, const Setup &setup,
                     const PanelF *panels, std::int32_t n_panels,
                     const ModuleF *modules, std::int32_t n_modules,
                     const BoxF *boxes, std::int32_t n_boxes, const float *data,
                     const std::uint8_t *mask, std::size_t voxels,
                     const float *reference, std::size_t reference_floats,
                     std::size_t corner_floats, bool in_place) {
  Slot &s = g_slots[slot_index % kSlots];
  if (s.busy || !s.make())
    return false;
  if (!s.d_panels.reserve(sizeof(PanelF) *
                          static_cast<std::size_t>(n_panels)) ||
      !s.d_modules.reserve(sizeof(ModuleF) *
                           static_cast<std::size_t>(n_modules)) ||
      !s.d_boxes.reserve(sizeof(BoxF) * static_cast<std::size_t>(n_boxes)) ||
      !s.d_data.reserve(sizeof(float) * voxels) || !s.d_mask.reserve(voxels) ||
      !s.d_reference.reserve(sizeof(float) * reference_floats) ||
      !s.d_corners.reserve(sizeof(float) * corner_floats) ||
      !s.d_profile.reserve(sizeof(float) * voxels) ||
      !s.d_out.reserve(sizeof(FitF) * static_cast<std::size_t>(n_boxes)) ||
      !s.h_data.reserve(sizeof(float) * voxels) || !s.h_mask.reserve(voxels) ||
      !s.h_reference.reserve(sizeof(float) * reference_floats) ||
      !s.h_out.reserve(sizeof(FitF) * static_cast<std::size_t>(n_boxes)))
    return ok(cudaErrorMemoryAllocation, "allocating memory");
  // The batch into this slot's pinned memory, so that the caller may refill it
  // at once; then everything else queued on the slot's stream.
  if (!in_place) { // packed straight into the pinned staging otherwise
    std::memcpy(s.h_data.p, data, sizeof(float) * voxels);
    std::memcpy(s.h_mask.p, mask, voxels);
    std::memcpy(s.h_reference.p, reference, sizeof(float) * reference_floats);
  }
  if (!ok(cudaMemcpy(s.d_panels.p, panels, sizeof(PanelF) * n_panels,
                     cudaMemcpyHostToDevice),
          "copying panels") ||
      (n_modules > 0 &&
       !ok(cudaMemcpy(s.d_modules.p, modules, sizeof(ModuleF) * n_modules,
                      cudaMemcpyHostToDevice),
           "copying modules")) ||
      !ok(cudaMemcpy(s.d_boxes.p, boxes, sizeof(BoxF) * n_boxes,
                     cudaMemcpyHostToDevice),
          "copying boxes"))
    return false;
  cudaEventRecord(s.marks[0], s.stream);
  if (!ok(cudaMemcpyAsync(s.d_data.p, s.h_data.p, sizeof(float) * voxels,
                          cudaMemcpyHostToDevice, s.stream),
          "copying pixels") ||
      !ok(cudaMemcpyAsync(s.d_mask.p, s.h_mask.p, voxels,
                          cudaMemcpyHostToDevice, s.stream),
          "copying masks") ||
      !ok(cudaMemcpyAsync(s.d_reference.p, s.h_reference.p,
                          sizeof(float) * reference_floats,
                          cudaMemcpyHostToDevice, s.stream),
          "copying references"))
    return false;
  cudaEventRecord(s.marks[1], s.stream);
  fit_kernel<<<n_boxes, kThreads, 0, s.stream>>>(
      setup, static_cast<const PanelF *>(s.d_panels.p),
      static_cast<const ModuleF *>(s.d_modules.p),
      static_cast<const BoxF *>(s.d_boxes.p), n_boxes,
      static_cast<const float *>(s.d_data.p),
      static_cast<const std::uint8_t *>(s.d_mask.p),
      static_cast<const float *>(s.d_reference.p),
      static_cast<float *>(s.d_corners.p), static_cast<float *>(s.d_profile.p),
      static_cast<FitF *>(s.d_out.p));
  if (!ok(cudaGetLastError(), "launching the fit"))
    return false;
  cudaEventRecord(s.marks[2], s.stream);
  if (!ok(cudaMemcpyAsync(s.h_out.p, s.d_out.p, sizeof(FitF) * n_boxes,
                          cudaMemcpyDeviceToHost, s.stream),
          "copying the fits back"))
    return false;
  cudaEventRecord(s.marks[3], s.stream);
  s.n_boxes = n_boxes;
  s.busy = true;
  return true;
}

bool fit_cuda_collect(std::int32_t slot_index, FitF *out) {
  Slot &s = g_slots[slot_index % kSlots];
  if (!s.busy)
    return false;
  s.busy = false;
  if (!ok(cudaStreamSynchronize(s.stream), "fitting"))
    return false;
  std::memcpy(out, s.h_out.p,
              sizeof(FitF) * static_cast<std::size_t>(s.n_boxes));
  for (std::int32_t m = 0; m < 3; ++m) {
    float ms = 0.0f;
    if (cudaEventElapsedTime(&ms, s.marks[m], s.marks[m + 1]) == cudaSuccess)
      g_seconds[m] += 1e-3 * static_cast<double>(ms);
  }
  return true;
}

void fit_cuda_times(double out[3]) {
  for (std::int32_t m = 0; m < 3; ++m)
    out[m] = g_seconds[m];
}

//: Why no CUDA device is usable: the shared layer's (cuda_device.hh).
std::string fit_cuda_unavailable_reason() {
  return mxi::cuda::unavailable_reason();
}

const char *fit_cuda_name() {
  static const std::string name = mxi::cuda::device_name().empty()
                                      ? std::string()
                                      : mxi::cuda::device_name() + " (CUDA)";
  return name.empty() ? nullptr : name.c_str();
}

} // namespace mxi::fitdev

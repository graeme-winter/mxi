// Profile fitting on a Metal device: the batch's arrays into buffers the GPU
// shares with the CPU -- on Apple silicon one memory, so nothing crosses a bus
// -- one threadgroup of 128 a box running fit_metal.metal, and the fits read
// back where the GPU wrote them. Two batches may be in flight, each in its own
// buffers, so that one fits while the CPU packs the next.

#include "metal_device.hh"
#include <Foundation/Foundation.hpp>
#include <Metal/Metal.hpp>
#include <cstdint>
#include <dispatch/dispatch.h>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <string>

#include "fit_batch.hh"
#include "output.hh"

// The compiled shader, embedded by CMake so that the program carries its own.
extern "C" const unsigned char mxi_fit_metallib[];
extern "C" const unsigned long mxi_fit_metallib_size;

namespace mxi {

namespace {

constexpr std::int32_t kThreads = 128; // fit_metal.metal's K_THREADS

class Pool {
public:
  Pool() : pool_(NS::AutoreleasePool::alloc()->init()) {}
  ~Pool() { pool_->release(); }
  Pool(const Pool &) = delete;
  Pool &operator=(const Pool &) = delete;

private:
  NS::AutoreleasePool *pool_;
};

//: A shared buffer, kept and grown between batches.
struct Shared {
  MTL::Buffer *buffer = nullptr;
  std::size_t size = 0;
  bool reserve(MTL::Device *device, std::size_t bytes) {
    if (bytes <= size && buffer != nullptr)
      return true;
    if (buffer)
      buffer->release();
    buffer = device->newBuffer(bytes > 0 ? bytes : 16,
                               MTL::ResourceStorageModeShared);
    size = buffer ? bytes : 0;
    return buffer != nullptr;
  }
  void *contents() const { return buffer->contents(); }
};

struct FitMetal {
  MTL::Device *device = nullptr;
  MTL::CommandQueue *queue = nullptr;
  MTL::ComputePipelineState *pipeline = nullptr;
  std::string name;
  //: One batch in flight each: its own buffers, and its command buffer until
  //: it is collected, so that one fits while the next is packed and copied.
  struct Slot {
    Shared panels, modules, boxes, data, mask, reference, corners, profile, out;
    MTL::CommandBuffer *command = nullptr;
    std::size_t n_boxes = 0;
  };
  Slot slots[kFitSlots];
  std::int32_t next_ticket = 0;
  double seconds[3] = {0.0, 0.0, 0.0}; // copying in, the kernel, reading back

  bool ready() const { return pipeline != nullptr; }

  void build() {
    Pool pool;
    device = mxi::metal::device();
    if (device == nullptr)
      return;
    std::string why;
    MTL::Library *library = mxi::metal::load_library(
        device, mxi_fit_metallib, mxi_fit_metallib_size, &why);
    if (library == nullptr) {
      mxi::eprint("Metal profile fitting: could not load the shader library: "
                  "%s\n",
                  why.c_str());
      return;
    }
    MTL::ComputePipelineState *state =
        mxi::metal::pipeline(device, library, "fit_kernel",
                             static_cast<NS::UInteger>(kThreads), &why);
    library->release();
    if (state == nullptr) {
      mxi::eprint("Metal profile fitting: %s\n", why.c_str());
      return;
    }
    queue = device->newCommandQueue();
    if (queue == nullptr) {
      state->release();
      return;
    }
    pipeline = state;
    name = mxi::metal::device_name(device) + " (Metal)";
  }

  static FitMetal &instance() {
    static FitMetal it;
    static std::once_flag once;
    std::call_once(once, [] { it.build(); });
    return it;
  }
};

double now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

} // namespace

bool fit_batch_destination(std::size_t voxels, std::size_t reference_floats,
                           FitDestination *out) {
  FitMetal &m = FitMetal::instance();
  if (!m.ready())
    return false;
  FitMetal::Slot &s = m.slots[m.next_ticket % kFitSlots];
  if (s.command != nullptr)
    return false;
  if (!s.data.reserve(m.device, sizeof(float) * voxels) ||
      !s.mask.reserve(m.device, voxels) ||
      !s.reference.reserve(m.device, sizeof(float) * reference_floats))
    return false;
  *out = {static_cast<float *>(s.data.contents()),
          static_cast<std::uint8_t *>(s.mask.contents()),
          static_cast<float *>(s.reference.contents())};
  return true;
}

std::int32_t fit_batch_submit(const FitBatch &batch) {
  FitMetal &m = FitMetal::instance();
  if (!m.ready() || batch.boxes.empty())
    return -1;
  const std::int32_t ticket = m.next_ticket;
  FitMetal::Slot &s = m.slots[ticket % kFitSlots];
  if (s.command != nullptr)
    return -1; // not collected: the caller collects before reusing a slot
  Pool pool;
  const std::int32_t n_boxes = static_cast<std::int32_t>(batch.boxes.size());
  const double t0 = now();
  if (!s.panels.reserve(m.device,
                        sizeof(mxi::fitdev::PanelF) * batch.panels.size()) ||
      !s.modules.reserve(m.device,
                         sizeof(mxi::fitdev::ModuleF) * batch.modules.size()) ||
      !s.boxes.reserve(m.device,
                       sizeof(mxi::fitdev::BoxF) * batch.boxes.size()) ||
      !s.data.reserve(m.device, sizeof(float) * batch.voxels) ||
      !s.mask.reserve(m.device, batch.voxels) ||
      !s.reference.reserve(m.device, sizeof(float) * batch.reference_floats) ||
      !s.corners.reserve(m.device, sizeof(float) * batch.corner_floats) ||
      !s.profile.reserve(m.device, sizeof(float) * batch.voxels) ||
      !s.out.reserve(m.device, sizeof(mxi::fitdev::FitF) * batch.boxes.size()))
    return -1;
  std::memcpy(s.panels.contents(), batch.panels.data(),
              sizeof(mxi::fitdev::PanelF) * batch.panels.size());
  if (!batch.modules.empty())
    std::memcpy(s.modules.contents(), batch.modules.data(),
                sizeof(mxi::fitdev::ModuleF) * batch.modules.size());
  std::memcpy(s.boxes.contents(), batch.boxes.data(),
              sizeof(mxi::fitdev::BoxF) * batch.boxes.size());
  // Packed straight into these buffers, when the batch is in place: nothing
  // to copy.
  if (!batch.in_place) {
    std::memcpy(s.data.contents(), batch.data_at, sizeof(float) * batch.voxels);
    std::memcpy(s.mask.contents(), batch.mask_at, batch.voxels);
    std::memcpy(s.reference.contents(), batch.reference_at,
                sizeof(float) * batch.reference_floats);
  }
  m.seconds[0] += now() - t0;

  MTL::CommandBuffer *command = m.queue->commandBuffer();
  if (command == nullptr)
    return -1;
  MTL::ComputeCommandEncoder *encoder = command->computeCommandEncoder();
  if (encoder == nullptr)
    return -1;
  encoder->setComputePipelineState(m.pipeline);
  encoder->setBytes(&batch.setup, sizeof(mxi::fitdev::Setup), 0);
  encoder->setBuffer(s.panels.buffer, 0, 1);
  encoder->setBuffer(s.boxes.buffer, 0, 2);
  encoder->setBytes(&n_boxes, sizeof(std::int32_t), 3);
  encoder->setBuffer(s.data.buffer, 0, 4);
  encoder->setBuffer(s.mask.buffer, 0, 5);
  encoder->setBuffer(s.reference.buffer, 0, 6);
  encoder->setBuffer(s.corners.buffer, 0, 7);
  encoder->setBuffer(s.profile.buffer, 0, 8);
  encoder->setBuffer(s.out.buffer, 0, 9);
  encoder->setBuffer(s.modules.buffer, 0, 10);
  // dispatchThreadgroups, a threadgroup a box, as the kernel indexes them.
  encoder->dispatchThreadgroups(
      MTL::Size(static_cast<NS::UInteger>(n_boxes), 1, 1),
      MTL::Size(kThreads, 1, 1));
  encoder->endEncoding();
  command->commit();
  // Kept past this pool's end, until it is collected.
  s.command = command->retain();
  s.n_boxes = batch.boxes.size();
  ++m.next_ticket;
  return ticket;
}

bool fit_batch_collect(std::int32_t ticket,
                       std::vector<mxi::fitdev::FitF> *out) {
  FitMetal &m = FitMetal::instance();
  FitMetal::Slot &s = m.slots[ticket % kFitSlots];
  if (s.command == nullptr)
    return false;
  Pool pool;
  s.command->waitUntilCompleted();
  const bool done = s.command->status() == MTL::CommandBufferStatusCompleted;
  if (done)
    m.seconds[1] += s.command->GPUEndTime() - s.command->GPUStartTime();
  else
    mxi::eprint("Metal profile fitting: the command buffer failed\n");
  s.command->release();
  s.command = nullptr;
  if (!done)
    return false;
  const double t0 = now();
  out->resize(s.n_boxes);
  std::memcpy(out->data(), s.out.contents(),
              sizeof(mxi::fitdev::FitF) * s.n_boxes);
  m.seconds[2] += now() - t0;
  return true;
}

bool fit_batch_device(const FitBatch &batch,
                      std::vector<mxi::fitdev::FitF> *out) {
  if (batch.boxes.empty()) {
    out->clear();
    return true;
  }
  const std::int32_t ticket = fit_batch_submit(batch);
  return ticket >= 0 && fit_batch_collect(ticket, out);
}

const char *fit_device_name() {
  FitMetal &m = FitMetal::instance();
  return m.ready() ? m.name.c_str() : nullptr;
}

std::string fit_device_unavailable_reason() {
  return FitMetal::instance().ready()
             ? std::string()
             : std::string(
                   "no Metal device, or its shader library would not load (any "
                   "message above says which)");
}

void fit_device_times(double out[3]) {
  FitMetal &m = FitMetal::instance();
  for (std::int32_t s = 0; s < 3; ++s)
    out[s] = m.seconds[s];
}

} // namespace mxi

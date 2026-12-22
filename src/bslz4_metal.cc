// The Metal side of bslz4_gpu.hh: dext_metal.metal's bslz4_decode, one SIMD
// group a bitshuffle block, two a threadgroup, each group's LZ4 output in its
// own 8 KB of threadgroup memory and from there, transposed back, into the
// frame. Its work is bslz4_device.hh's, transcribed; bench_bslz4_gpu compares
// every frame it decodes with decompress::image()'s.
//
// The GPU shares the CPU's memory, so every buffer here is shared: the chunk
// is copied into one (`upload`, a memcpy), and the frame is read back by
// another (`download`, a memcpy too).

#include "bslz4_gpu.hh"

#include <Foundation/Foundation.hpp>
#include <Metal/Metal.hpp>

#include <chrono>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "bslz4_device.hh"
#include "metal_device.hh"

// The shader library dext_metal.metal is compiled into, embedded at build
// time; bslz4_decode is in it beside the threshold's kernels.
extern "C" const unsigned char mxi_dext_metallib[];
extern "C" const unsigned long mxi_dext_metallib_size;

namespace mxi::gpu::bslz4 {
namespace {

namespace dev = mxi::bslz4_device;
// dext_metal.metal's kDecodeGroups, kDecodeBytes and kDecodeStage.
constexpr NS::UInteger kGroups = 2;
static_assert(dev::kMaxBlockBytes == 8192 && dev::kStageBytes == 4096,
              "dext_metal.metal's kDecodeBytes and kDecodeStage must match");

// As dext_metal.cc's: metal-cpp's objects are autoreleased.
class Pool {
public:
  Pool() : pool_(NS::AutoreleasePool::alloc()->init()) {}
  ~Pool() { pool_->release(); }
  Pool(const Pool &) = delete;
  Pool &operator=(const Pool &) = delete;

private:
  NS::AutoreleasePool *pool_;
};

// The device and the decoder's pipeline, built once for the process.
class Kernel {
public:
  static Kernel &instance() {
    static Kernel kernel;
    return kernel;
  }
  MTL::Device *device() const { return device_; }
  MTL::ComputePipelineState *pipeline() {
    std::call_once(once_, [this] {
      if (device_ == nullptr)
        return;
      Pool pool;
      std::string why;
      MTL::Library *library = mxi::metal::load_library(
          device_, mxi_dext_metallib, mxi_dext_metallib_size, &why);
      if (library == nullptr) {
        error_ = "loading the embedded shader library: " + why;
        return;
      }
      pipeline_ = mxi::metal::pipeline(device_, library, "bslz4_decode",
                                       kGroups * 32, &why);
      if (pipeline_ == nullptr)
        error_ = why;
      library->release();
    });
    if (pipeline_ == nullptr)
      throw std::runtime_error("Metal: " + (error_.empty()
                                               ? std::string("no device")
                                               : error_));
    return pipeline_;
  }

private:
  Kernel() : device_(mxi::metal::device()) {}
  MTL::Device *device_ = nullptr;
  std::once_flag once_;
  MTL::ComputePipelineState *pipeline_ = nullptr;
  std::string error_;
};

// pinned()'s buffers, by the pointer handed out, to release them by it.
class Pinned {
public:
  static Pinned &instance() {
    static Pinned pinned;
    return pinned;
  }
  void *add(MTL::Buffer *buffer) {
    std::lock_guard<std::mutex> lock(mutex_);
    buffers_[buffer->contents()] = buffer;
    return buffer->contents();
  }
  void remove(void *pointer) {
    MTL::Buffer *buffer = nullptr;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      const auto found = buffers_.find(pointer);
      if (found == buffers_.end())
        return;
      buffer = found->second;
      buffers_.erase(found);
    }
    buffer->release();
  }

private:
  std::mutex mutex_;
  std::unordered_map<void *, MTL::Buffer *> buffers_;
};

MTL::Buffer *shared(std::size_t bytes) {
  MTL::Buffer *buffer = Kernel::instance().device()->newBuffer(
      bytes, MTL::ResourceStorageModeShared);
  if (buffer == nullptr)
    throw std::runtime_error("Metal: could not allocate " +
                             std::to_string(bytes) + " bytes");
  return buffer;
}

void grow(MTL::Buffer **buffer, std::size_t bytes) {
  if (*buffer != nullptr && (*buffer)->length() >= bytes)
    return;
  if (*buffer != nullptr)
    (*buffer)->release();
  *buffer = nullptr;
  *buffer = shared(bytes > 0 ? bytes : 1);
}

double since(std::chrono::steady_clock::time_point from) {
  return std::chrono::duration<double, std::milli>(
             std::chrono::steady_clock::now() - from)
      .count();
}

} // namespace

struct Decoder::State {
  MTL::CommandQueue *queue = nullptr;
  MTL::Buffer *chunk = nullptr;
  MTL::Buffer *offsets = nullptr;
  MTL::Buffer *frame = nullptr;
  MTL::Buffer *failed = nullptr;
};

const char *Decoder::backend() { return "Metal"; }

bool Decoder::available() { return Kernel::instance().device() != nullptr; }

Decoder::Decoder() : state_(new State) {
  MTL::Device *const device = Kernel::instance().device();
  if (device == nullptr)
    throw std::runtime_error("Metal: no device");
  state_->queue = device->newCommandQueue();
  if (state_->queue == nullptr)
    throw std::runtime_error("Metal: could not create a command queue");
  state_->failed = shared(2 * sizeof(std::uint32_t)); // corrupt, declined
}

Decoder::~Decoder() {
  for (MTL::Buffer *b :
       {state_->chunk, state_->offsets, state_->frame, state_->failed})
    if (b != nullptr)
      b->release();
  if (state_->queue != nullptr)
    state_->queue->release();
  delete state_;
}

void *Decoder::pinned(std::size_t bytes) {
  if (Kernel::instance().device() == nullptr || bytes == 0)
    return nullptr;
  return Pinned::instance().add(shared(bytes));
}

void Decoder::unpin(void *pointer) {
  if (pointer != nullptr)
    Pinned::instance().remove(pointer);
}

Times Decoder::decode(const std::uint8_t *chunk, std::size_t size,
                      std::uint32_t element, std::size_t pixels) {
  State &s = *state_;
  MTL::ComputePipelineState *const pipeline = Kernel::instance().pipeline();
  Pool pool;

  // The index on the host: a walk over the blocks' size prefixes.
  const dev::Index ix = dev::index(chunk, size, element, pixels);
  if (std::size_t{ix.block_elements} * element > dev::kMaxBlockBytes)
    throw std::runtime_error("bitshuffle blocks larger than the device takes");
  const std::uint32_t blocks = static_cast<std::uint32_t>(ix.offset.size());
  const std::size_t bytes = pixels * element;

  Times t;
  const auto copied = std::chrono::steady_clock::now();
  grow(&s.chunk, size);
  grow(&s.offsets, ix.offset.size() * sizeof(std::uint32_t));
  grow(&s.frame, bytes);
  std::memcpy(s.chunk->contents(), chunk, size);
  if (blocks > 0)
    std::memcpy(s.offsets->contents(), ix.offset.data(),
                ix.offset.size() * sizeof(std::uint32_t));
  // The raw tail, fewer than eight elements, as stored; the kernel writes
  // only the blocks before it.
  if (ix.tail_bytes > 0)
    std::memcpy(static_cast<std::uint8_t *>(s.frame->contents()) + bytes -
                    ix.tail_bytes,
                chunk + ix.tail_offset, ix.tail_bytes);
  static_cast<std::uint32_t *>(s.failed->contents())[0] = 0;
  static_cast<std::uint32_t *>(s.failed->contents())[1] = 0;
  t.upload = since(copied);
  if (blocks == 0)
    return t;

  MTL::CommandBuffer *const commands = s.queue->commandBuffer();
  if (commands == nullptr)
    throw std::runtime_error("Metal: could not create a command buffer");
  MTL::ComputeCommandEncoder *const encoder = commands->computeCommandEncoder();
  if (encoder == nullptr)
    throw std::runtime_error("Metal: could not create a compute encoder");
  const std::uint32_t chunk_size = static_cast<std::uint32_t>(size);
  encoder->setComputePipelineState(pipeline);
  encoder->setBuffer(s.chunk, 0, 0);
  encoder->setBytes(&chunk_size, sizeof(chunk_size), 1);
  encoder->setBuffer(s.offsets, 0, 2);
  encoder->setBytes(&blocks, sizeof(blocks), 3);
  encoder->setBytes(&ix.block_elements, sizeof(ix.block_elements), 4);
  encoder->setBytes(&ix.last_elements, sizeof(ix.last_elements), 5);
  encoder->setBytes(&element, sizeof(element), 6);
  encoder->setBuffer(s.frame, 0, 7);
  encoder->setBuffer(s.failed, 0, 8);
  encoder->dispatchThreadgroups(
      MTL::Size((blocks + kGroups - 1) / kGroups, 1, 1),
      MTL::Size(kGroups * 32, 1, 1));
  encoder->endEncoding();
  commands->commit();
  commands->waitUntilCompleted();
  if (commands->status() != MTL::CommandBufferStatusCompleted)
    throw std::runtime_error("Metal: the decoder did not complete");
  const std::uint32_t failed =
      static_cast<const std::uint32_t *>(s.failed->contents())[0];
  t.declined = static_cast<const std::uint32_t *>(s.failed->contents())[1];
  if (failed != 0)
    throw std::runtime_error(std::to_string(failed) +
                             " bitshuffle blocks did not decode on the device");
  t.decode = (commands->GPUEndTime() - commands->GPUStartTime()) * 1000.0;
  return t;
}

double Decoder::upload(const std::uint8_t * /*frame*/, std::size_t /*bytes*/) {
  return 0.0;
}

void Decoder::download(std::uint8_t *host, std::size_t bytes) {
  if (state_->frame == nullptr || state_->frame->length() < bytes)
    throw std::runtime_error("Metal: no frame decoded to read back");
  std::memcpy(host, state_->frame->contents(), bytes);
}

} // namespace mxi::gpu::bslz4

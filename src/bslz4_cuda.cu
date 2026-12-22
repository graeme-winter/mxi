// The device side of bslz4_gpu.hh: one warp a bitshuffle block, four warps a
// block of threads, each warp's LZ4 output in its own 8 KB of shared memory
// and from there, transposed back, into the frame. The decoder's work is
// bslz4_device.hh's, the same functions test_bslz4_device runs on the CPU
// against decompress::image(); what this adds is the launch and the buffers.

#include "bslz4_gpu.hh"

#include <cuda_runtime.h>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "bslz4_device.hh"

namespace mxi::gpu::bslz4 {
namespace {

namespace dev = mxi::bslz4_device;
// Each warp has 8 KB of output and 4 KB of stage: 24 KB a block.
constexpr std::uint32_t kWarpsPerBlock = 2;

void ok(cudaError_t status, const char *what) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string("CUDA: ") + what + ": " +
                             cudaGetErrorString(status));
}

__global__ void __launch_bounds__(kWarpsPerBlock * dev::kWarp)
    decode_kernel(const std::uint8_t *chunk, std::uint32_t chunk_size,
                  const std::uint32_t *offsets, std::uint32_t blocks,
                  std::uint32_t block_elements, std::uint32_t last_elements,
                  std::uint32_t element, std::uint8_t *frame,
                  std::uint32_t *failed) {
  __shared__ __align__(16) std::uint8_t scratch[kWarpsPerBlock]
                                                [dev::kMaxBlockBytes];
  __shared__ __align__(16) std::uint8_t stage[kWarpsPerBlock]
                                              [dev::kStageBytes];
  const std::uint32_t warp = threadIdx.x / dev::kWarp;
  const std::uint32_t lane = threadIdx.x % dev::kWarp;
  const std::uint32_t b = blockIdx.x * kWarpsPerBlock + warp;
  // A whole warp leaves together; nothing below waits on the other warps.
  if (b >= blocks)
    return;
  const std::uint32_t elements = b + 1 == blocks ? last_elements
                                                 : block_elements;
  std::uint8_t *const at =
      frame + static_cast<std::size_t>(b) * block_elements * element;
  const dev::Status status =
      dev::block(chunk, chunk_size, offsets[b], elements, element,
                 stage[warp], scratch[warp], at, dev::DeviceWarp{lane});
  // failed[0] the corrupt blocks, failed[1] the declined.
  if (status != dev::Status::decoded && lane == 0)
    atomicAdd(&failed[status == dev::Status::corrupt ? 0 : 1], 1u);
}

} // namespace

struct Decoder::State {
  cudaStream_t stream = nullptr;
  cudaEvent_t marks[3] = {nullptr, nullptr, nullptr};
  std::uint8_t *chunk = nullptr;
  std::size_t chunk_capacity = 0;
  std::uint32_t *offsets = nullptr;
  std::uint32_t *pinned_offsets = nullptr;
  std::size_t offsets_capacity = 0;
  std::uint8_t *frame = nullptr;
  std::size_t frame_capacity = 0;
  std::uint32_t *failed = nullptr;
  std::uint32_t *pinned_failed = nullptr;
};

Decoder::Decoder() : state_(new State) {
  ok(cudaStreamCreateWithFlags(&state_->stream, cudaStreamNonBlocking),
     "cudaStreamCreate");
  for (cudaEvent_t &e : state_->marks)
    ok(cudaEventCreate(&e), "cudaEventCreate");
  ok(cudaMalloc(&state_->failed, 2 * sizeof(std::uint32_t)), "cudaMalloc");
  ok(cudaMallocHost(&state_->pinned_failed, 2 * sizeof(std::uint32_t)),
     "cudaMallocHost");
}

Decoder::~Decoder() {
  cudaStreamSynchronize(state_->stream);
  cudaFree(state_->chunk);
  cudaFree(state_->offsets);
  cudaFreeHost(state_->pinned_offsets);
  cudaFree(state_->frame);
  cudaFree(state_->failed);
  cudaFreeHost(state_->pinned_failed);
  for (cudaEvent_t e : state_->marks)
    cudaEventDestroy(e);
  cudaStreamDestroy(state_->stream);
  delete state_;
}

const char *Decoder::backend() { return "CUDA"; }

bool Decoder::available() {
  int devices = 0;
  return cudaGetDeviceCount(&devices) == cudaSuccess && devices > 0;
}

void *Decoder::pinned(std::size_t bytes) {
  void *p = nullptr;
  return cudaMallocHost(&p, bytes) == cudaSuccess ? p : nullptr;
}

void Decoder::unpin(void *pointer) { cudaFreeHost(pointer); }

namespace {
template <typename P>
void grow(P **device, std::size_t *capacity, std::size_t bytes) {
  if (bytes <= *capacity)
    return;
  cudaFree(*device);
  *device = nullptr;
  ok(cudaMalloc(reinterpret_cast<void **>(device), bytes), "cudaMalloc");
  *capacity = bytes;
}
} // namespace

Times Decoder::decode(const std::uint8_t *chunk, std::size_t size,
                      std::uint32_t element, std::size_t pixels) {
  State &s = *state_;
  // The index on the host: a walk over the blocks' size prefixes.
  const dev::Index ix = dev::index(chunk, size, element, pixels);
  if (std::size_t{ix.block_elements} * element > dev::kMaxBlockBytes)
    throw std::runtime_error("bitshuffle blocks larger than the device takes");
  const std::size_t blocks = ix.offset.size();
  const std::size_t bytes = pixels * element;

  grow(&s.chunk, &s.chunk_capacity, size);
  grow(&s.frame, &s.frame_capacity, bytes);
  if (blocks * sizeof(std::uint32_t) > s.offsets_capacity) {
    cudaFree(s.offsets);
    cudaFreeHost(s.pinned_offsets);
    s.offsets = nullptr;
    s.pinned_offsets = nullptr;
    s.offsets_capacity = 0;
    ok(cudaMalloc(&s.offsets, blocks * sizeof(std::uint32_t)), "cudaMalloc");
    ok(cudaMallocHost(&s.pinned_offsets, blocks * sizeof(std::uint32_t)),
       "cudaMallocHost");
    s.offsets_capacity = blocks * sizeof(std::uint32_t);
  }
  for (std::size_t b = 0; b < blocks; ++b)
    s.pinned_offsets[b] = ix.offset[b];

  ok(cudaEventRecord(s.marks[0], s.stream), "cudaEventRecord");
  ok(cudaMemcpyAsync(s.chunk, chunk, size, cudaMemcpyHostToDevice, s.stream),
     "copying the chunk");
  ok(cudaMemcpyAsync(s.offsets, s.pinned_offsets,
                     blocks * sizeof(std::uint32_t), cudaMemcpyHostToDevice,
                     s.stream),
     "copying the block index");
  ok(cudaMemsetAsync(s.failed, 0, 2 * sizeof(std::uint32_t), s.stream),
     "cudaMemset");
  ok(cudaEventRecord(s.marks[1], s.stream), "cudaEventRecord");
  if (blocks > 0) {
    const std::uint32_t grid = static_cast<std::uint32_t>(
        (blocks + kWarpsPerBlock - 1) / kWarpsPerBlock);
    decode_kernel<<<grid, kWarpsPerBlock * dev::kWarp, 0, s.stream>>>(
        s.chunk, static_cast<std::uint32_t>(size), s.offsets,
        static_cast<std::uint32_t>(blocks), ix.block_elements,
        ix.last_elements, element, s.frame, s.failed);
    ok(cudaGetLastError(), "launching the decoder");
  }
  // The raw tail, fewer than eight elements, as stored.
  if (ix.tail_bytes > 0)
    ok(cudaMemcpyAsync(s.frame + bytes - ix.tail_bytes,
                       chunk + ix.tail_offset, ix.tail_bytes,
                       cudaMemcpyHostToDevice, s.stream),
       "copying the tail");
  ok(cudaEventRecord(s.marks[2], s.stream), "cudaEventRecord");
  ok(cudaMemcpyAsync(s.pinned_failed, s.failed, 2 * sizeof(std::uint32_t),
                     cudaMemcpyDeviceToHost, s.stream),
     "reading the failures back");
  ok(cudaStreamSynchronize(s.stream), "cudaStreamSynchronize");
  if (*s.pinned_failed != 0)
    throw std::runtime_error(std::to_string(*s.pinned_failed) +
                             " bitshuffle blocks did not decode on the device");

  Times t;
  t.declined = s.pinned_failed[1];
  float ms = 0.0f;
  ok(cudaEventElapsedTime(&ms, s.marks[0], s.marks[1]), "upload time");
  t.upload = ms;
  ok(cudaEventElapsedTime(&ms, s.marks[1], s.marks[2]), "decode time");
  t.decode = ms;
  return t;
}

double Decoder::upload(const std::uint8_t *frame, std::size_t bytes) {
  State &s = *state_;
  grow(&s.frame, &s.frame_capacity, bytes);
  ok(cudaEventRecord(s.marks[0], s.stream), "cudaEventRecord");
  ok(cudaMemcpyAsync(s.frame, frame, bytes, cudaMemcpyHostToDevice, s.stream),
     "copying the frame");
  ok(cudaEventRecord(s.marks[1], s.stream), "cudaEventRecord");
  ok(cudaStreamSynchronize(s.stream), "cudaStreamSynchronize");
  float ms = 0.0f;
  ok(cudaEventElapsedTime(&ms, s.marks[0], s.marks[1]), "upload time");
  return ms;
}

void Decoder::download(std::uint8_t *host, std::size_t bytes) {
  State &s = *state_;
  ok(cudaMemcpyAsync(host, s.frame, bytes, cudaMemcpyDeviceToHost, s.stream),
     "copying the frame back");
  ok(cudaStreamSynchronize(s.stream), "cudaStreamSynchronize");
}

} // namespace mxi::gpu::bslz4

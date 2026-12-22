// A bitshuffle+LZ4 chunk decoded on the GPU (bslz4_device.hh has the decoder
// and why), for measuring against decompressing on the CPU and handing the
// GPU the frame, which is what mxi find --gpu does. Not yet called by mxi
// find; tests/spots/bench_bslz4_gpu.cc is what calls it.
//
// Two implementations: bslz4_cuda.cu, and bslz4_metal.cc over
// dext_metal.metal's bslz4_decode. On Metal the GPU shares the CPU's memory,
// so there is no upload: a frame the CPU decodes into a shared buffer is
// already the GPU's, and a chunk is copied into one, which is what `upload`
// then times.
//
// C++17 and no CUDA or Metal header, so that C++20 code can call it and the
// .cu can be compiled as the rest of the CUDA code is.

#ifndef MXI_BSLZ4_GPU_HH
#define MXI_BSLZ4_GPU_HH

#include <cstddef>
#include <cstdint>

namespace mxi::gpu::bslz4 {

//: Milliseconds: the kernel by the device's own clock; the upload by the
//: device's on CUDA, by the host's on Metal, where it is a memcpy.
struct Times {
  double upload = 0.0; // the chunk and its block index, to the device
  double decode = 0.0; // the kernel
  // Blocks the device declined, compressed less than twice (kStageBytes):
  // when any were, the device's frame is incomplete and the frame is the
  // CPU's to decode.
  std::uint32_t declined = 0;
};

//: Device buffers, a stream and events, grown to the largest frame seen.
class Decoder {
public:
  Decoder();
  ~Decoder();
  Decoder(const Decoder &) = delete;
  Decoder &operator=(const Decoder &) = delete;

  //: The frame decoded on the device from `chunk` (`size` bytes, pinned) of
  //: `pixels` elements of `element` bytes. Throws std::runtime_error if the
  //: chunk does not index (bslz4_device::index) or a block does not decode;
  //: Times::declined counts the blocks it left for the CPU.
  Times decode(const std::uint8_t *chunk, std::size_t size,
               std::uint32_t element, std::size_t pixels);

  //: The frame uploaded already decoded (`bytes`, pinned), as mxi find --gpu
  //: does now; milliseconds on the device's clock. On Metal nothing, and 0:
  //: mxi find decodes into a buffer the GPU shares.
  double upload(const std::uint8_t *frame, std::size_t bytes);

  //: The device's frame back, to compare.
  void download(std::uint8_t *host, std::size_t bytes);

  //: Whether there is a device to decode on, and which kind.
  static bool available();
  static const char *backend();

  static void *pinned(std::size_t bytes);
  static void unpin(void *pointer);

private:
  struct State;
  State *state_;
};

} // namespace mxi::gpu::bslz4

#endif // MXI_BSLZ4_GPU_HH

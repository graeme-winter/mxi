// A bitshuffle+LZ4 chunk decoded on the CUDA device (bslz4_device.hh has the
// decoder and why), for measuring against decompressing on the CPU and
// uploading the frame, which is what mxi find --gpu does. Not yet called by
// mxi find; tests/spots/bench_bslz4_gpu.cc is what calls it.
//
// C++17 and no CUDA header, so that C++20 code can call it and the .cu can be
// compiled as the rest of the CUDA code is.

#ifndef MXI_BSLZ4_GPU_HH
#define MXI_BSLZ4_GPU_HH

#include <cstddef>
#include <cstdint>

namespace mxi::gpu::bslz4 {

//: Device time, milliseconds, from the device's own clock.
struct Times {
  double upload = 0.0; // the chunk and its block index, over PCIe
  double decode = 0.0; // the kernel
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
  //: chunk does not index (bslz4_device::index) or a block does not decode.
  Times decode(const std::uint8_t *chunk, std::size_t size,
               std::uint32_t element, std::size_t pixels);

  //: The frame uploaded already decoded (`bytes`, pinned), as mxi find --gpu
  //: does now; milliseconds on the device's clock.
  double upload(const std::uint8_t *frame, std::size_t bytes);

  //: The device's frame back, to compare.
  void download(std::uint8_t *host, std::size_t bytes);

  //: Whether there is a device to decode on.
  static bool available();

  static void *pinned(std::size_t bytes);
  static void unpin(void *pointer);

private:
  struct State;
  State *state_;
};

} // namespace mxi::gpu::bslz4

#endif // MXI_BSLZ4_GPU_HH

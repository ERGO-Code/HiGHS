#pragma once

// Internals shared by the Objective-C++ files of the Metal backend of HiPDLP:
// the device, its command queue and the device memory, and how kernels are
// launched. Not part of the runtime API, which is in metal_runtime.h.

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "HConfig.h"
#include "metal_runtime.h"

#if !__has_feature(objc_arc)
#error "The Metal backend of HiPDLP must be compiled with -fobjc-arc"
#endif

#ifdef HIGHSINT64
typedef int64_t HighsInt;
#else
typedef int HighsInt;
#endif

namespace hipdlp_metal {

const NSUInteger kThreadsPerGroup = 256;
// Cap on the threadgroups of a reduction: each one writes partial sums
const NSUInteger kMaxReductionGroups = 1024;
const NSUInteger kMaxPartials = 3;
// Width of a SIMD-group on the Apple GPUs that the backend accepts. The
// SpMV dispatch and the reductions of the kernels depend on it.
const NSUInteger kSimdWidth = 32;
// Commit the queued kernels to the GPU every so many launches
const int kMaxDispatchesPerCommandBuffer = 64;

// Float-float value: a float2 in the kernels, so 8-byte aligned
struct alignas(8) Df64 {
  float hi;
  float lo;
};
static_assert(sizeof(Df64) == 8, "Df64 must match the Metal float2");

// Splits a double exactly into float-float on the host
inline Df64 toDf64(double value) {
  const float hi = static_cast<float>(value);
  if (!std::isfinite(hi)) return {hi, 0.0f};
  return {hi, static_cast<float>(value - static_cast<double>(hi))};
}

struct BufferRef {
  id<MTLBuffer> buffer = nil;
  NSUInteger offset = 0;
};

// One kernel launch, kept whole so that a graph can replay it
struct Dispatch {
  id<MTLComputePipelineState> pipeline = nil;
  std::vector<std::pair<NSUInteger, BufferRef>> buffers;
  std::vector<std::pair<NSUInteger, std::vector<uint8_t>>> bytes;
  NSUInteger groups = 0;
};

}  // namespace hipdlp_metal

struct MetalStream {
  bool capturing = false;
  std::vector<hipdlp_metal::Dispatch> captured;
};

struct MetalGraph {
  std::vector<hipdlp_metal::Dispatch> dispatches;
};

namespace hipdlp_metal {

// One context serves the whole process. Each runtime call holds its mutex,
// and a reduction waits for its result before releasing it, so concurrent
// solves interleave their work on the queue safely: the queue keeps the order
// of each thread's work.
class MetalContext {
 public:
  std::recursive_mutex mutex;

  static MetalContext& get() {
    static MetalContext* context = new MetalContext();
    return *context;
  }

  // The GPU, or nil if there is none the backend can use
  id<MTLDevice> device() {
    if (!device_tried_) {
      device_tried_ = true;
      id<MTLDevice> device = MTLCreateSystemDefaultDevice();
      // The kernels rely on the 32-wide SIMD-groups of Apple GPUs (M1 is
      // Apple7). Intel and AMD GPUs in Intel Macs would give wrong results.
      if (device != nil && [device supportsFamily:MTLGPUFamilyApple7])
        device_ = device;
      else if (device != nil)
        setMessage(metalErrorNoDevice,
                   std::string("the Metal device ") + [[device name] UTF8String] +
                       " is not an Apple silicon GPU");
      else
        setMessage(metalErrorNoDevice, "no Metal device");
    }
    return device_;
  }

  // Sets up the queue and compiles the kernels, once
  metalError_t initialise() {
    if (initialised_) return init_error_;
    initialised_ = true;
    init_error_ = initialiseOnce();
    return init_error_;
  }

  // Records an error for metalGetLastError(), with its message if any
  void setError(metalError_t error, const std::string& message) {
    if (last_error_ == metalSuccess) last_error_ = error;
    if (!message.empty()) setMessage(error, message);
  }

  metalError_t takeLastError() {
    const metalError_t error = last_error_;
    last_error_ = metalSuccess;
    return error;
  }

  // The message recorded with the latest error of this kind, if any
  const char* message(metalError_t error) const {
    return error == message_error_ && !message_.empty() ? message_.c_str()
                                                        : nullptr;
  }

  id<MTLBuffer> newSharedBuffer(size_t size) {
    return [device_ newBufferWithLength:std::max<size_t>(size, 16)
                                options:MTLResourceStorageModeShared];
  }

  metalError_t allocate(void** ptr, size_t size) {
    *ptr = nullptr;
    const metalError_t error = initialise();
    if (error != metalSuccess) return error;
    // Never zero bytes, so that every allocation has its own address
    const NSUInteger length = std::max<size_t>(size, 16);
    id<MTLBuffer> buffer = newSharedBuffer(length);
    if (buffer == nil) return metalErrorMemoryAllocation;
    void* contents = [buffer contents];
    allocations_[reinterpret_cast<uintptr_t>(contents)] = {buffer, length};
    *ptr = contents;
    return metalSuccess;
  }

  metalError_t release(void* ptr) {
    if (ptr == nullptr) return metalSuccess;
    // The GPU may still use the buffer
    const metalError_t error = synchronize();
    auto it = allocations_.find(reinterpret_cast<uintptr_t>(ptr));
    if (it == allocations_.end()) return metalErrorInvalidValue;
    allocations_.erase(it);
    return error;
  }

  // The buffer holding a device pointer, possibly inside an allocation
  bool resolve(const void* ptr, BufferRef& ref) {
    if (ptr == nullptr) {
      ref.buffer = dummy_;
      ref.offset = 0;
      return true;
    }
    const uintptr_t address = reinterpret_cast<uintptr_t>(ptr);
    auto it = allocations_.upper_bound(address);
    if (it == allocations_.begin()) return false;
    --it;
    if (address >= it->first + it->second.length) return false;
    ref.buffer = it->second.buffer;
    ref.offset = address - it->first;
    return true;
  }

  id<MTLComputePipelineState> pipeline(const char* name) {
    auto it = pipelines_.find(name);
    if (it != pipelines_.end()) return it->second;
    NSError* error = nil;
    id<MTLFunction> function =
        [library_ newFunctionWithName:[NSString stringWithUTF8String:name]];
    id<MTLComputePipelineState> state =
        function == nil ? nil
                        : [device_ newComputePipelineStateWithFunction:function
                                                                 error:&error];
    if (state == nil || [state maxTotalThreadsPerThreadgroup] < kThreadsPerGroup ||
        [state threadExecutionWidth] != kSimdWidth) {
      setError(metalErrorCompilation,
               std::string("cannot create Metal pipeline ") + name);
      return nil;
    }
    pipelines_[name] = state;
    return state;
  }

  // Runs a dispatch now, or records it if the stream is capturing
  void submit(Dispatch&& dispatch, metalStream_t stream) {
    if (dispatch.groups == 0) return;
    if (stream != nullptr && stream->capturing) {
      stream->captured.push_back(std::move(dispatch));
      return;
    }
    encode(dispatch);
  }

  void encode(const Dispatch& dispatch) {
    if (dispatch.groups == 0) return;
    if (encoder_ == nil) {
      command_buffer_ = [queue_ commandBuffer];
      encoder_ = [command_buffer_ computeCommandEncoder];
    }
    [encoder_ setComputePipelineState:dispatch.pipeline];
    for (const auto& b : dispatch.buffers)
      [encoder_ setBuffer:b.second.buffer
                   offset:b.second.offset
                  atIndex:b.first];
    for (const auto& b : dispatch.bytes)
      [encoder_ setBytes:b.second.data()
                  length:b.second.size()
                 atIndex:b.first];
    [encoder_ dispatchThreadgroups:MTLSizeMake(dispatch.groups, 1, 1)
             threadsPerThreadgroup:MTLSizeMake(kThreadsPerGroup, 1, 1)];
    if (++dispatches_in_buffer_ >= kMaxDispatchesPerCommandBuffer) commit();
  }

  // Sends the queued kernels to the GPU without waiting
  void commit() {
    if (encoder_ == nil) return;
    [encoder_ endEncoding];
    [command_buffer_ commit];
    in_flight_.push_back(command_buffer_);
    encoder_ = nil;
    command_buffer_ = nil;
    dispatches_in_buffer_ = 0;
  }

  // Waits until the GPU has done all the queued work
  metalError_t synchronize() {
    commit();
    metalError_t result = metalSuccess;
    for (id<MTLCommandBuffer> buffer : in_flight_) {
      [buffer waitUntilCompleted];
      if ([buffer status] == MTLCommandBufferStatusError) {
        NSError* error = [buffer error];
        setError(metalErrorLaunchFailure,
                 error ? [[error localizedDescription] UTF8String]
                       : "Metal command buffer failed");
        result = metalErrorLaunchFailure;
      }
    }
    in_flight_.clear();
    return result;
  }

  // The buffer for the partial sums of reductions
  id<MTLBuffer> partials() { return partials_; }

 private:
  struct Allocation {
    id<MTLBuffer> buffer;
    NSUInteger length;
  };

  bool device_tried_ = false;
  bool initialised_ = false;
  metalError_t init_error_ = metalSuccess;
  id<MTLDevice> device_ = nil;
  id<MTLCommandQueue> queue_ = nil;
  id<MTLLibrary> library_ = nil;
  id<MTLBuffer> dummy_ = nil;
  id<MTLBuffer> partials_ = nil;
  id<MTLCommandBuffer> command_buffer_ = nil;
  id<MTLComputeCommandEncoder> encoder_ = nil;
  int dispatches_in_buffer_ = 0;
  std::vector<id<MTLCommandBuffer>> in_flight_;
  std::map<uintptr_t, Allocation> allocations_;
  std::map<std::string, id<MTLComputePipelineState>> pipelines_;
  metalError_t last_error_ = metalSuccess;
  metalError_t message_error_ = metalSuccess;
  std::string message_;

  void setMessage(metalError_t error, const std::string& message) {
    message_error_ = error;
    message_ = message;
  }

  metalError_t initialiseOnce();
};

inline NSUInteger groupsFor(NSUInteger threads) {
  return (threads + kThreadsPerGroup - 1) / kThreadsPerGroup;
}

inline NSUInteger reductionGroupsFor(NSUInteger n) {
  return std::min(std::max<NSUInteger>(groupsFor(n), 1), kMaxReductionGroups);
}

// Builds a dispatch; on an error it records it and submits nothing
class DispatchBuilder {
 public:
  DispatchBuilder(MetalContext& context, const char* kernel, NSUInteger groups)
      : context_(context) {
    const metalError_t error = context.initialise();
    if (error != metalSuccess) {
      context.setError(error, "");
      ok_ = false;
      return;
    }
    dispatch_.pipeline = context.pipeline(kernel);
    dispatch_.groups = groups;
    ok_ = dispatch_.pipeline != nil;
  }

  DispatchBuilder& buffer(NSUInteger index, const void* ptr) {
    BufferRef ref;
    if (!context_.resolve(ptr, ref)) {
      context_.setError(metalErrorInvalidValue,
                        "pointer is not Metal device memory");
      ok_ = false;
    }
    dispatch_.buffers.push_back({index, ref});
    return *this;
  }

  DispatchBuilder& rawBuffer(NSUInteger index, id<MTLBuffer> buffer) {
    BufferRef ref;
    ref.buffer = buffer;
    dispatch_.buffers.push_back({index, ref});
    return *this;
  }

  DispatchBuilder& partials(NSUInteger index) {
    return rawBuffer(index, context_.partials());
  }

  template <typename T>
  DispatchBuilder& bytes(NSUInteger index, const T& value) {
    const uint8_t* p = reinterpret_cast<const uint8_t*>(&value);
    dispatch_.bytes.push_back({index, std::vector<uint8_t>(p, p + sizeof(T))});
    return *this;
  }

  bool submit(metalStream_t stream) {
    if (!ok_) return false;
    context_.submit(std::move(dispatch_), stream);
    return true;
  }

 private:
  MetalContext& context_;
  Dispatch dispatch_;
  bool ok_ = true;
};

// Waits for a reduction and adds up its partial sums in double
inline metalError_t sumPartials(MetalContext& context, NSUInteger groups,
                                NSUInteger count, double* sums) {
  const metalError_t error = context.synchronize();
  const double* partials =
      static_cast<const double*>([context.partials() contents]);
  for (NSUInteger k = 0; k < count; k++) sums[k] = 0.0;
  for (NSUInteger g = 0; g < groups; g++)
    for (NSUInteger k = 0; k < count; k++) sums[k] += partials[g * count + k];
  return error;
}

}  // namespace hipdlp_metal

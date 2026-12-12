// NVIDIA CUDA backend for the batched direct-SSA kernel.
//
// One CUDA thread runs one trajectory. The kernel implements the same algorithm
// as the Metal Shading Language reference kernel
// (engine/gpu/MetalSsaBackend.mm): same PCG32 seeding and draw order, same
// two-pass propensity accumulation, same output-time recording.
//
// The two backends are NOT bit-identical. The same claim appears in
// MetalSsaBackend.mm and in docs/GPU_BATCH_SSA_EVALUATION.md, and nothing in
// this repository has ever compared the two backends. Seeding and draw order
// are integer-only and no compiler reassociates them, so trajectories provably
// agree up to the first floating-point divergence. After that they may differ,
// because:
//   * nvcc and the Metal compiler contract floating-point multiply-adds
//     independently. The propensity chain (prop *= eff), the prefix sum
//     (cum += ...) and observable accumulation (sum += ...) are all mul-add
//     shaped, and `cum` is order-sensitive, so one differing contraction can
//     change which reaction is selected and diverge the trajectory from there.
//   * -logf() lowers to nvcc's libdevice implementation while MSL's log() is a
//     different library with its own last-ulp behaviour.
// Everything here is float32, as it is in the Metal kernel, so results are
// never bit-identical to the float64 CPU pool either.
//
// Differences from the Metal kernel:
//   * the working population lives in the per-trajectory device slice rather
//     than in a 64-entry register array, because CUDA cannot keep a
//     dynamically indexed local array in registers;
//   * buffers are allocated with cudaMalloc/cudaMemcpy instead of
//     MTLResourceStorageModeShared, so device memory is not host-mapped;
//   * buffer index arithmetic is widened to size_t. The Metal shader computes
//     the same indices entirely in uint. The results agree until
//     batchSize * numOutputPoints * numObservables reaches 2^32 — about a
//     16 GiB observable buffer, past which Metal wraps and this does not.
//     Neither backend validates that product.
//   * resource lifetime: Metal uploads the static network arrays once in its
//     constructor and reuses them, whereas this backend allocates and uploads
//     all sixteen buffers inside every simulate() call. modelPrepTimeMs and
//     totalWallTimeMs are therefore NOT comparable between the two backends.
//
// When no device is visible the backend reports itself unavailable and the
// caller falls back to the CPU pool; it never approximates a result.

#include "engine/gpu/GpuSsaBackend.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace bng::engine {

namespace {

std::size_t checkedCudaBytes(std::size_t count, std::size_t itemSize) {
    if (count != 0 && itemSize > std::numeric_limits<std::size_t>::max() / count)
        throw std::runtime_error("CUDA backend: batch output buffer size overflow");
    return count * itemSize;
}

// Centered Welford online moments prevent catastrophic variance cancellation
// when ensemble means are large relative to standard deviations (e.g. > 1e7).
struct RunningMoments {
    std::size_t count = 0;
    double mean = 0.0;
    double m2 = 0.0;

    void add(double value) {
        ++count;
        const double delta = value - mean;
        mean += delta / static_cast<double>(count);
        m2 += delta * (value - mean);
    }

    double average() const {
        return count > 0 ? mean : 0.0;
    }

    double standardDeviation() const {
        if (count == 0) return 0.0;
        if (std::isnan(m2)) return m2;
        return std::sqrt(std::max(0.0, m2 / static_cast<double>(count)));
    }
};

const char* cudaErrorText(cudaError_t status) {
    const char* text = cudaGetErrorString(status);
    return text != nullptr ? text : "unknown CUDA error";
}

void checkCuda(cudaError_t status, const char* what) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string("CUDA backend: ") + what + ": " +
                                 cudaErrorText(status));
    }
}

void checkCudaLast(const char* what) {
    checkCuda(cudaGetLastError(), what);
}

// Owning device allocation; released on every exit path, including throws.
class CudaBuffer {
public:
    CudaBuffer() = default;
    CudaBuffer(std::size_t bytes) { allocate(bytes); }
    ~CudaBuffer() { reset(); }

    CudaBuffer(const CudaBuffer&) = delete;
    CudaBuffer& operator=(const CudaBuffer&) = delete;

    CudaBuffer(CudaBuffer&& other) noexcept
        : ptr_(other.ptr_), bytes_(other.bytes_) {
        other.ptr_ = nullptr;
        other.bytes_ = 0;
    }

    void allocate(std::size_t bytes) {
        reset();
        // Zero-length allocations are legal in CUDA, but an empty vector gives
        // a null pointer that the kernel would still dereference, so keep one
        // byte of slack instead.
        const std::size_t request = (bytes > 0) ? bytes : 1;
        checkCuda(cudaMalloc(&ptr_, request), "cudaMalloc failed");
        bytes_ = request;
    }

    void upload(const void* data, std::size_t bytes) {
        if (bytes == 0) return;
        checkCuda(cudaMemcpy(ptr_, data, bytes, cudaMemcpyHostToDevice),
                  "host-to-device copy failed");
    }

    void download(void* data, std::size_t bytes) {
        if (bytes == 0) return;
        checkCuda(cudaMemcpy(data, ptr_, bytes, cudaMemcpyDeviceToHost),
                  "device-to-host copy failed");
    }

    void reset() {
        if (ptr_ != nullptr) {
            cudaFree(ptr_);
            ptr_ = nullptr;
            bytes_ = 0;
        }
    }

    void* get() const { return ptr_; }
    std::size_t bytes() const { return bytes_; }

private:
    void* ptr_ = nullptr;
    std::size_t bytes_ = 0;
};

// ---------------------------------------------------------------------------
// Device kernel
// ---------------------------------------------------------------------------

struct __align__(8) Pcg32 {
    unsigned long long state;
    unsigned long long inc;

    __host__ __device__ void init(unsigned long long initstate, unsigned long long initseq) {
        state = 0ULL;
        inc = (initseq << 1ULL) | 1ULL;
        step();
        state += initstate;
        step();
    }

    __host__ __device__ void step() {
        state = state * 6364136223846793005ULL + inc;
    }

    __host__ __device__ unsigned int next_u32() {
        const unsigned long long oldstate = state;
        step();
        const unsigned long long xorshifted = ((oldstate >> 18u) ^ oldstate) >> 27u;
        const unsigned int rot = static_cast<unsigned int>(oldstate >> 59u);
        return (static_cast<unsigned int>(xorshifted) >> rot) |
               (static_cast<unsigned int>(xorshifted) << ((0u - rot) & 31u));
    }

    __host__ __device__ float next_float01() {
        const unsigned int v = next_u32();
        return (static_cast<float>(v >> 8) + 1.0f) / 16777218.0f;
    }
};

__device__ __forceinline__ float evalObsCuda(
    unsigned int g,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const int* __restrict__ y
) {
    float sum = 0.0f;
    const unsigned int start = obsOffsets[g];
    const unsigned int end = obsOffsets[g + 1];
    for (unsigned int i = start; i < end; ++i) {
        sum += obsWeights[i] * static_cast<float>(y[obsSpecies[i]]);
    }
    return sum;
}

__device__ __forceinline__ float evalObsCudaChecked(
    unsigned int g,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const int* __restrict__ y,
    bool& precisionOk
) {
    double sum = 0.0;
    const unsigned int start = obsOffsets[g];
    const unsigned int end = obsOffsets[g + 1];
    for (unsigned int i = start; i < end; ++i) {
        const int pop = y[obsSpecies[i]];
        if (pop > 16777216 || pop < -16777216) {
            precisionOk = false;
            return 0.0f;
        }
        sum += static_cast<double>(obsWeights[i]) * static_cast<double>(pop);
    }
    if (!isfinite(sum) || fabs(sum) > 16777216.0) {
        precisionOk = false;
        return 0.0f;
    }
    return static_cast<float>(sum);
}

__device__ float evalVmCuda(
    unsigned int vmOffset,
    unsigned int vmLen,
    const BatchVmInstr* __restrict__ vmCode,
    const float* obsCache,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const int* __restrict__ y,
    bool& ok,
    bool& precisionOk
) {
    float stack[32];
    unsigned int top = 0u;
    unsigned int pc = 0u;
    while (pc < vmLen) {
        const BatchVmInstr ins = vmCode[vmOffset + pc++];
        const uint8_t op = ins.op;
        if (op == 0u) {
            stack[top++] = ins.value;
        } else if (op == 1u) {
            if (ins.index < 64u) {
                stack[top++] = obsCache[ins.index];
            } else {
                const float ov = evalObsCudaChecked(
                    ins.index, obsOffsets, obsSpecies, obsWeights, y, precisionOk);
                if (!precisionOk) return 0.0f;
                stack[top++] = ov;
            }
        } else if (op == 2u) {
            float b = stack[--top]; stack[top - 1u] += b;
        } else if (op == 3u) {
            float b = stack[--top]; stack[top - 1u] -= b;
        } else if (op == 4u) {
            float b = stack[--top]; stack[top - 1u] *= b;
        } else if (op == 5u) {
            float b = stack[--top];
            if (b == 0.0f) { ok = false; return 0.0f; }
            stack[top - 1u] /= b;
        } else if (op == 6u) {
            float b = stack[--top]; stack[top - 1u] = powf(stack[top - 1u], b);
        } else if (op == 7u) {
            stack[top - 1u] = -stack[top - 1u];
        } else if (op == 8u) {
            stack[top - 1u] = expf(stack[top - 1u]);
        } else if (op == 9u) {
            stack[top - 1u] = logf(stack[top - 1u]);
        } else if (op == 10u) {
            stack[top - 1u] = sqrtf(stack[top - 1u]);
        } else if (op == 11u) {
            stack[top - 1u] = sinf(stack[top - 1u]);
        } else if (op == 12u) {
            stack[top - 1u] = cosf(stack[top - 1u]);
        } else if (op == 13u) {
            stack[top - 1u] = tanf(stack[top - 1u]);
        } else if (op == 14u) {
            stack[top - 1u] = fabsf(stack[top - 1u]);
        } else if (op == 15u) {
            float b = stack[--top];
            float a = stack[top - 1u];
            if (!isfinite(a) || !isfinite(b)) { ok = false; return 0.0f; }
            stack[top - 1u] = fminf(a, b);
        } else if (op == 16u) {
            float b = stack[--top];
            float a = stack[top - 1u];
            if (!isfinite(a) || !isfinite(b)) { ok = false; return 0.0f; }
            stack[top - 1u] = fmaxf(a, b);
        } else if (op == 17u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] < b) ? 1.0f : 0.0f;
        } else if (op == 18u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] <= b) ? 1.0f : 0.0f;
        } else if (op == 19u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] > b) ? 1.0f : 0.0f;
        } else if (op == 20u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] >= b) ? 1.0f : 0.0f;
        } else if (op == 21u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] == b) ? 1.0f : 0.0f;
        } else if (op == 22u) {
            float b = stack[--top]; stack[top - 1u] = (stack[top - 1u] != b) ? 1.0f : 0.0f;
        } else if (op == 23u) {
            float cond = stack[--top];
            if (cond == 0.0f || isnan(cond)) pc = ins.index;
        } else if (op == 24u) {
            pc = ins.index;
        } else if (op == 25u) {
            const int pop = y[ins.index];
            if (pop > 16777216 || pop < -16777216) {
                precisionOk = false;
                return 0.0f;
            }
            stack[top++] = fmaxf(0.0f, static_cast<float>(pop) - ins.value);
        } else {
            ok = false;
            return 0.0f;
        }
    }
    if (top != 1u || !isfinite(stack[0])) {
        ok = false;
        return 0.0f;
    }
    return fmaxf(0.0f, stack[0]);
}

__device__ __forceinline__ float computePropensity(
    unsigned int r,
    const float* __restrict__ rateConstants,
    const uint8_t* __restrict__ reactionFlags,
    const unsigned int* __restrict__ rxnVmOffsets,
    const unsigned int* __restrict__ rxnVmLens,
    const BatchVmInstr* __restrict__ vmCode,
    const float* obsCache,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const unsigned int* __restrict__ reactantOffsets,
    const unsigned int* __restrict__ reactantSpecies,
    const float* __restrict__ reactantStoichOffsets,
    const int* __restrict__ y,
    bool& ok,
    bool& precisionOk
) {
    const uint8_t flags = reactionFlags[r];
    float prop = rateConstants[r];
    if ((flags & 2u) != 0u) {
        prop = evalVmCuda(rxnVmOffsets[r], rxnVmLens[r], vmCode, obsCache,
                          obsOffsets, obsSpecies, obsWeights, y, ok, precisionOk);
        if (!ok || !precisionOk) return 0.0f;
    }
    const unsigned int rStart = reactantOffsets[r];
    const unsigned int rEnd = reactantOffsets[r + 1];
    if ((flags & 1u) != 0u) {
        for (unsigned int i = rStart; i < rEnd; ++i) {
            const int pop = y[reactantSpecies[i]];
            if (static_cast<float>(pop) <= reactantStoichOffsets[i]) return 0.0f;
        }
        return prop;
    }
    for (unsigned int i = rStart; i < rEnd; ++i) {
        const int pop = y[reactantSpecies[i]];
        const float offset = reactantStoichOffsets[i];
        const float eff = fmaxf(0.0f, static_cast<float>(pop) - offset);
        prop *= eff;
    }
    return prop;
}

__device__ void recordObservables(
    unsigned int trajId,
    unsigned int timeIdx,
    const GpuSimParams& params,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const int* __restrict__ y,
    float* __restrict__ trajectoryObservables,
    int* __restrict__ trajectorySpecies
) {
    // The species grid is part of the common result contract even when the
    // model declares no observables.
    int* speciesOut = trajectorySpecies +
        (static_cast<size_t>(trajId) * params.numOutputPoints + timeIdx) *
            params.numSpecies;
    for (unsigned int s = 0; s < params.numSpecies; ++s) {
        speciesOut[s] = y[s];
    }
    if (params.numObservables == 0) return;
    float* obsOut = trajectoryObservables +
        (static_cast<size_t>(trajId) * params.numOutputPoints + timeIdx) *
            params.numObservables;
    for (unsigned int g = 0; g < params.numObservables; ++g) {
        obsOut[g] = evalObsCuda(g, obsOffsets, obsSpecies, obsWeights, y);
    }
}

__global__ void cuda_batch_direct_ssa(
    GpuSimParams params,
    const float* __restrict__ rateConstants,
    const unsigned int* __restrict__ reactantOffsets,
    const unsigned int* __restrict__ reactantSpecies,
    const float* __restrict__ reactantStoichOffsets,
    const unsigned int* __restrict__ reactChangeOffsets,
    const unsigned int* __restrict__ reactChangeSpecies,
    const unsigned int* __restrict__ prodChangeOffsets,
    const unsigned int* __restrict__ prodChangeSpecies,
    const unsigned int* __restrict__ obsOffsets,
    const unsigned int* __restrict__ obsSpecies,
    const float* __restrict__ obsWeights,
    const float* __restrict__ outputTimes,
    const int* __restrict__ initialSpecies,
    int* __restrict__ trajectoryStates,
    float* __restrict__ trajectoryObservables,
    unsigned int* __restrict__ trajectoryEventCounts,
    int* __restrict__ trajectorySpecies,
    const uint8_t* __restrict__ reactionFlags,
    const unsigned int* __restrict__ rxnVmOffsets,
    const unsigned int* __restrict__ rxnVmLens,
    const BatchVmInstr* __restrict__ vmCode,
    unsigned int* __restrict__ errorFlags
) {
    const unsigned int trajId = blockIdx.x * blockDim.x + threadIdx.x;
    if (trajId >= params.batchSize) return;

    int* y = trajectoryStates + static_cast<size_t>(trajId) * params.numSpecies;
    for (unsigned int s = 0; s < params.numSpecies; ++s) {
        y[s] = initialSpecies[s];
    }

    float obsCache[64];

    Pcg32 rng;
    rng.init(123456789ULL + params.baseSeed, static_cast<unsigned long long>(trajId));

    // Relative elapsed time in [0, duration] in native double precision so
    // large tStart offsets and small tau steps never suffer float32 clock stall.
    const double duration = static_cast<double>(params.tEnd);
    const double stepDt = (params.numOutputPoints > 1u)
        ? (duration / static_cast<double>(params.numOutputPoints - 1u))
        : duration;
    const double timeTol = fmin(16.0 * 1.1920929e-7 * duration, 1e-3 * stepDt);

    double t = 0.0;
    unsigned int nextOutputTime = 0;
    unsigned int ssaStepCount = 0;
    unsigned int stagnantTimeSteps = 0;
    unsigned int stagnantProgressWindows = 0;
    double lastProgressT = 0.0;
    const bool hasExplicitStepCap =
        (params.maxSimStepsSpecified != 0u || params.maxSimSteps > 0u);
    const unsigned int kDefaultGpuMaxSimSteps = 50000000u;

    // Initial state output
    while (nextOutputTime < params.numOutputPoints &&
           static_cast<double>(outputTimes[nextOutputTime]) <= t + timeTol) {
        recordObservables(trajId, nextOutputTime, params, obsOffsets, obsSpecies, obsWeights,
                          y, trajectoryObservables, trajectorySpecies);
        ++nextOutputTime;
    }

    // Direct SSA main loop
    while (t < duration) {
        while (nextOutputTime < params.numOutputPoints &&
               static_cast<double>(outputTimes[nextOutputTime]) <= t + timeTol) {
            recordObservables(trajId, nextOutputTime, params, obsOffsets, obsSpecies, obsWeights,
                              y, trajectoryObservables, trajectorySpecies);
            ++nextOutputTime;
        }

        if (hasExplicitStepCap && ssaStepCount >= params.maxSimSteps) {
            break;
        }
        if (!hasExplicitStepCap && ssaStepCount >= kDefaultGpuMaxSimSteps) {
            errorFlags[trajId] = 5u;
            trajectoryEventCounts[trajId] = ssaStepCount;
            return;
        }

        bool precisionOk = true;
        if (params.hasFunctional != 0u) {
            const unsigned int limit = (params.numObservables < 64u) ? params.numObservables : 64u;
            for (unsigned int g = 0; g < limit; ++g) {
                obsCache[g] = evalObsCudaChecked(
                    g, obsOffsets, obsSpecies, obsWeights, y, precisionOk);
                if (!precisionOk) {
                    errorFlags[trajId] = 4u;
                    trajectoryEventCounts[trajId] = ssaStepCount;
                    return;
                }
            }
        }

        // Pass 1: compute total propensity in double precision and guard
        // float32 / 24-bit RNG dynamic range so slow channels are never starved.
        bool ok = true;
        double totalPropensity = 0.0;
        double minPosProp = 1.0e308;
        for (unsigned int r = 0; r < params.numReactions; ++r) {
            const float p = computePropensity(r, rateConstants, reactionFlags,
                                              rxnVmOffsets, rxnVmLens, vmCode, obsCache,
                                              obsOffsets, obsSpecies, obsWeights,
                                              reactantOffsets, reactantSpecies,
                                              reactantStoichOffsets, y, ok, precisionOk);
            if (!precisionOk) {
                errorFlags[trajId] = 4u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
            if (!ok) {
                errorFlags[trajId] = 1u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
            if (p > 0.0f) {
                const double pd = static_cast<double>(p);
                if (pd < minPosProp) minPosProp = pd;
                totalPropensity += pd;
            }
        }

        if (!isfinite(totalPropensity) ||
            (minPosProp < 1.0e308 && totalPropensity > minPosProp * 1e5)) {
            errorFlags[trajId] = 2u;
            trajectoryEventCounts[trajId] = ssaStepCount;
            return;
        }

        if (totalPropensity <= 0.0) {
            t = duration;
            break;
        }

        const float r1 = rng.next_float01();
        const double tau = -log(static_cast<double>(r1)) / totalPropensity;
        if (!isfinite(tau) || tau < 0.0) {
            errorFlags[trajId] = 2u;
            trajectoryEventCounts[trajId] = ssaStepCount;
            return;
        }

        if (t + tau > duration) {
            t = duration;
            break;
        }

        const double eventTime = t + tau;
        if (eventTime <= t) {
            if (++stagnantTimeSteps >= 1024u) {
                errorFlags[trajId] = 5u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
        } else {
            stagnantTimeSteps = 0u;
        }
        if (!hasExplicitStepCap && ssaStepCount > 0u && (ssaStepCount & 0xFFFFu) == 0u) {
            const double progress = eventTime - lastProgressT;
            lastProgressT = eventTime;
            if (progress <= 0.0 || (duration > 0.0 && progress < duration * 1e-12)) {
                if (++stagnantProgressWindows >= 8u) {
                    errorFlags[trajId] = 5u;
                    trajectoryEventCounts[trajId] = ssaStepCount;
                    return;
                }
            } else {
                stagnantProgressWindows = 0u;
            }
        }
        while (nextOutputTime < params.numOutputPoints &&
               static_cast<double>(outputTimes[nextOutputTime]) < eventTime - timeTol) {
            recordObservables(trajId, nextOutputTime, params, obsOffsets, obsSpecies, obsWeights,
                              y, trajectoryObservables, trajectorySpecies);
            ++nextOutputTime;
        }

        t = eventTime;

        // Pass 2: reaction selection
        const float r2 = rng.next_float01();
        const double target = static_cast<double>(r2) * totalPropensity;
        double cum = 0.0;
        unsigned int selected = params.numReactions;
        unsigned int lastPositive = params.numReactions;
        for (unsigned int r = 0; r < params.numReactions; ++r) {
            const float p = computePropensity(r, rateConstants, reactionFlags,
                                              rxnVmOffsets, rxnVmLens, vmCode, obsCache,
                                              obsOffsets, obsSpecies, obsWeights,
                                              reactantOffsets, reactantSpecies,
                                              reactantStoichOffsets, y, ok, precisionOk);
            if (!precisionOk) {
                errorFlags[trajId] = 4u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
            if (!ok) {
                errorFlags[trajId] = 1u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
            if (p > 0.0f) {
                lastPositive = r;
                cum += static_cast<double>(p);
                if (cum >= target) {
                    selected = r;
                    break;
                }
            }
        }
        if (selected == params.numReactions) {
            selected = lastPositive;
        }
        if (selected >= params.numReactions) {
            t = duration;
            break;
        }

        // Fire reaction
        const unsigned int rcStart = reactChangeOffsets[selected];
        const unsigned int rcEnd = reactChangeOffsets[selected + 1];
        for (unsigned int i = rcStart; i < rcEnd; ++i) {
            const unsigned int s = reactChangeSpecies[i];
            if (y[s] > 0) y[s] -= 1;
        }

        const unsigned int pcStart = prodChangeOffsets[selected];
        const unsigned int pcEnd = prodChangeOffsets[selected + 1];
        for (unsigned int i = pcStart; i < pcEnd; ++i) {
            const unsigned int s = prodChangeSpecies[i];
            if (y[s] >= 2147483647) {
                errorFlags[trajId] = 3u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }
            y[s] += 1;
        }

        ++ssaStepCount;

        while (nextOutputTime < params.numOutputPoints &&
               static_cast<double>(outputTimes[nextOutputTime]) <= t + timeTol) {
            recordObservables(trajId, nextOutputTime, params, obsOffsets, obsSpecies, obsWeights,
                              y, trajectoryObservables, trajectorySpecies);
            ++nextOutputTime;
        }
    }

    // Fill remaining output points through tEnd
    while (nextOutputTime < params.numOutputPoints) {
        recordObservables(trajId, nextOutputTime, params, obsOffsets, obsSpecies, obsWeights,
                          y, trajectoryObservables, trajectorySpecies);
        ++nextOutputTime;
    }

    trajectoryEventCounts[trajId] = ssaStepCount;
}

// ---------------------------------------------------------------------------
// Host-side backend
// ---------------------------------------------------------------------------

class CudaSsaBackend final : public GpuSsaBackend {
public:
    explicit CudaSsaBackend(const FlattenedReactionNetwork& net) : net_(net) {
        int deviceCount = 0;
        const cudaError_t status = cudaGetDeviceCount(&deviceCount);
        if (status != cudaSuccess || deviceCount == 0) {
            throw std::runtime_error(
                "CUDA backend: no CUDA device available on this system");
        }
        checkCuda(cudaSetDevice(0), "cudaSetDevice failed");
    }

    const char* name() const noexcept override { return "cuda"; }

    BatchSsaMetrics simulate(const FlattenedReactionNetwork& net,
                             const BatchSsaOptions& options) override;

private:
    const FlattenedReactionNetwork& net_;
};

BatchSsaMetrics CudaSsaBackend::simulate(const FlattenedReactionNetwork& net,
                                         const BatchSsaOptions& options) {
    if (&net != &net_) {
        throw std::runtime_error(
            "CUDA backend: simulate() was given a different network than the one this "
            "backend was constructed with");
    }

    if (options.batchSize == 0 || options.batchSize > UINT32_MAX) {
        throw std::runtime_error("CUDA backend: batch_size must be in [1, UINT32_MAX]");
    }
    if (options.nSteps <= 0 || static_cast<uint64_t>(options.nSteps) + 1 > UINT32_MAX) {
        throw std::runtime_error("CUDA backend: n_steps must be positive and within uint32 range");
    }
    if (!std::isfinite(options.tStart) || !std::isfinite(options.tEnd) ||
        options.tEnd < options.tStart) {
        throw std::runtime_error(
            "CUDA backend: simulation interval must be finite with tEnd >= tStart");
    }
    if (options.maxSimSteps > UINT32_MAX) {
        throw std::runtime_error("CUDA backend: max_sim_steps exceeds uint32 range");
    }

    const auto tStartTotal = std::chrono::high_resolution_clock::now();

    const double duration = options.tEnd - options.tStart;
    const float durationF32 = static_cast<float>(duration);
    if (duration > 0.0 && (!std::isfinite(durationF32) || durationF32 <= 0.0f)) {
        throw std::runtime_error(
            "CUDA backend: simulation duration outside float32 normal range; falling back to CPU");
    }

    // Host pre-check: guard against extreme initial propensity dynamic range
    // exceeding float32 / 24-bit RNG selection resolution (> 1e5), and fail
    // closed to CPU when functional VM rates operate on populations > 2^24.
    {
        if (net.hasFunctional) {
            constexpr int32_t kMaxExactFloat32Int = 16777216;
            for (uint32_t s = 0; s < net.numSpecies; ++s) {
                if (net.initialSpecies[s] > kMaxExactFloat32Int ||
                    net.initialSpecies[s] < -kMaxExactFloat32Int) {
                    throw std::runtime_error(
                        "CUDA backend: functional rate with species count exceeding float32 "
                        "exact integer range (2^24); falling back to CPU");
                }
            }
            for (uint32_t g = 0; g < net.numObservables; ++g) {
                double obsVal = 0.0;
                for (uint32_t i = net.obsOffsets[g]; i < net.obsOffsets[g + 1]; ++i) {
                    obsVal += static_cast<double>(net.obsWeights[i]) *
                              static_cast<double>(net.initialSpecies[net.obsSpecies[i]]);
                }
                if (!std::isfinite(obsVal) || std::abs(obsVal) > 16777216.0) {
                    throw std::runtime_error(
                        "CUDA backend: functional rate with observable value exceeding float32 "
                        "exact integer range (2^24); falling back to CPU");
                }
            }
        }
        double initSumProp = 0.0;
        double initMinPosProp = std::numeric_limits<double>::infinity();
        for (uint32_t r = 0; r < net.numReactions; ++r) {
            const uint8_t flags = (r < net.reactionFlags.size())
                ? net.reactionFlags[r] : 0u;
            if ((flags & kBatchRxnFlagFunctional) != 0u) continue;
            double prop = static_cast<double>(net.rateConstants[r]);
            const uint32_t rStart = net.reactantOffsets[r];
            const uint32_t rEnd = net.reactantOffsets[r + 1];
            if ((flags & kBatchRxnFlagAbsoluteFlux) != 0u) {
                for (uint32_t i = rStart; i < rEnd; ++i) {
                    const double pop = static_cast<double>(
                        net.initialSpecies[net.reactantSpecies[i]]);
                    if (pop <= static_cast<double>(net.reactantStoichOffsets[i])) {
                        prop = 0.0;
                        break;
                    }
                }
            } else {
                for (uint32_t i = rStart; i < rEnd; ++i) {
                    const double pop = static_cast<double>(
                        net.initialSpecies[net.reactantSpecies[i]]);
                    const double eff = std::max(
                        0.0, pop - static_cast<double>(net.reactantStoichOffsets[i]));
                    prop *= eff;
                }
            }
            if (!std::isfinite(prop)) {
                throw std::runtime_error(
                    "CUDA backend: initial propensity overflows float32; falling back to CPU");
            }
            if (prop > 0.0) {
                initSumProp += prop;
                if (prop < initMinPosProp) initMinPosProp = prop;
            }
        }
        if (!std::isfinite(initSumProp) ||
            (initMinPosProp < std::numeric_limits<double>::infinity() &&
             initSumProp > initMinPosProp * 1e5)) {
            throw std::runtime_error(
                "CUDA backend: propensity dynamic range exceeds float32 resolution; falling back to CPU");
        }
    }

    uint64_t effectiveSeed = options.baseSeed;
    if (effectiveSeed == 0) {
        std::random_device rd;
        effectiveSeed = (static_cast<uint64_t>(rd()) << 32) ^ static_cast<uint64_t>(rd());
        if (effectiveSeed == 0) effectiveSeed = 1ULL;
    }

    BatchSsaMetrics metrics;
    metrics.batchSize = options.batchSize;
    metrics.observableNames = net.observableNames;

    const std::size_t numPoints = static_cast<std::size_t>(options.nSteps) + 1;
    const std::size_t numSpecies = net.numSpecies;
    const std::size_t numObs = net.numObservables;
    const std::size_t batchSize = options.batchSize;

    // Shift GPU clock to relative elapsed time [0, duration] while keeping
    // double-precision absolute output timestamps on the host.
    std::vector<float> outputTimes = detail::batchOutputTimes(options);
    metrics.timePoints = outputTimes;
    metrics.timePointsDouble.resize(numPoints);
    std::vector<float> relOutputTimes(numPoints, 0.0f);
    const double stepDouble = (options.nSteps > 0)
        ? (duration / static_cast<double>(options.nSteps))
        : 0.0;
    for (std::size_t i = 0; i < numPoints; ++i) {
        const double rel = static_cast<double>(i) * stepDouble;
        metrics.timePointsDouble[i] = options.tStart + rel;
        relOutputTimes[i] = static_cast<float>(rel);
        if (duration > 0.0 && i > 0 && relOutputTimes[i] <= relOutputTimes[i - 1]) {
            throw std::runtime_error(
                "CUDA backend: output time step underflows float32 resolution; falling back to CPU");
        }
    }

    GpuSimParams params;
    params.numSpecies = static_cast<uint32_t>(numSpecies);
    params.numReactions = net.numReactions;
    params.numObservables = static_cast<uint32_t>(numObs);
    params.numOutputPoints = static_cast<uint32_t>(numPoints);
    params.batchSize = static_cast<uint32_t>(batchSize);
    params.maxSimSteps = static_cast<uint32_t>(options.maxSimSteps);
    params.tStart = 0.0f;
    params.tEnd = durationF32;
    params.baseSeed = effectiveSeed;
    params.hasFunctional = net.hasFunctional ? 1u : 0u;
    params.maxSimStepsSpecified = options.maxSimStepsSpecified ? 1u : 0u;

    const std::size_t stateBytes = checkedCudaBytes(batchSize, numSpecies * sizeof(int32_t));
    const std::size_t obsBytes = checkedCudaBytes(
        checkedCudaBytes(batchSize, numPoints), numObs * sizeof(float));
    const std::size_t speciesBytes = checkedCudaBytes(
        checkedCudaBytes(batchSize, numPoints), numSpecies * sizeof(int32_t));
    const std::size_t eventBytes = batchSize * sizeof(uint32_t);
    const std::size_t errorBytes = batchSize * sizeof(uint32_t);
    const std::size_t timesBytes = numPoints * sizeof(float);

    std::vector<uint8_t> rxnFlags = net.reactionFlags;
    if (rxnFlags.size() < net.numReactions) {
        rxnFlags.resize(net.numReactions, 0u);
    }
    std::vector<uint32_t> vmOffsets = net.rxnVmOffsets;
    if (vmOffsets.size() < net.numReactions) {
        vmOffsets.resize(net.numReactions, 0u);
    }
    std::vector<uint32_t> vmLens = net.rxnVmLens;
    if (vmLens.size() < net.numReactions) {
        vmLens.resize(net.numReactions, 0u);
    }

    const auto tStartPrep = std::chrono::high_resolution_clock::now();
    CudaBuffer dRateConstants(net.rateConstants.size() * sizeof(float));
    CudaBuffer dReactionFlags(rxnFlags.size() * sizeof(uint8_t));
    CudaBuffer dRxnVmOffsets(vmOffsets.size() * sizeof(uint32_t));
    CudaBuffer dRxnVmLens(vmLens.size() * sizeof(uint32_t));
    CudaBuffer dVmCode(net.vmCode.size() * sizeof(BatchVmInstr));
    CudaBuffer dReactantOffsets(net.reactantOffsets.size() * sizeof(uint32_t));
    CudaBuffer dReactantSpecies(net.reactantSpecies.size() * sizeof(uint32_t));
    CudaBuffer dReactantStoichOffsets(net.reactantStoichOffsets.size() * sizeof(float));
    CudaBuffer dReactChangeOffsets(net.reactChangeOffsets.size() * sizeof(uint32_t));
    CudaBuffer dReactChangeSpecies(net.reactChangeSpecies.size() * sizeof(uint32_t));
    CudaBuffer dProdChangeOffsets(net.prodChangeOffsets.size() * sizeof(uint32_t));
    CudaBuffer dProdChangeSpecies(net.prodChangeSpecies.size() * sizeof(uint32_t));
    CudaBuffer dObsOffsets(net.obsOffsets.size() * sizeof(uint32_t));
    CudaBuffer dObsSpecies(net.obsSpecies.size() * sizeof(uint32_t));
    CudaBuffer dObsWeights(net.obsWeights.size() * sizeof(float));
    CudaBuffer dInitialSpecies(net.initialSpecies.size() * sizeof(int32_t));
    CudaBuffer dOutputTimes(timesBytes);
    CudaBuffer dStates(stateBytes);
    CudaBuffer dObservables(obsBytes);
    CudaBuffer dEventCounts(eventBytes);
    CudaBuffer dSpeciesHistory(speciesBytes);
    CudaBuffer dErrorFlags(errorBytes);
    const auto tEndPrep = std::chrono::high_resolution_clock::now();
    metrics.modelPrepTimeMs =
        std::chrono::duration<double, std::milli>(tEndPrep - tStartPrep).count();

    const std::size_t staticBytes = dRateConstants.bytes() + dReactionFlags.bytes() +
        dRxnVmOffsets.bytes() + dRxnVmLens.bytes() + dVmCode.bytes() +
        dReactantOffsets.bytes() +
        dReactantSpecies.bytes() + dReactantStoichOffsets.bytes() +
        dReactChangeOffsets.bytes() + dReactChangeSpecies.bytes() +
        dProdChangeOffsets.bytes() + dProdChangeSpecies.bytes() + dObsOffsets.bytes() +
        dObsSpecies.bytes() + dObsWeights.bytes() + dInitialSpecies.bytes();
    metrics.memoryUsageBytes =
        staticBytes + dOutputTimes.bytes() + dStates.bytes() + dObservables.bytes() +
        dSpeciesHistory.bytes() + dEventCounts.bytes() + dErrorFlags.bytes();

    // Host -> Device
    const auto tStartH2D = std::chrono::high_resolution_clock::now();
    dRateConstants.upload(net.rateConstants.data(), net.rateConstants.size() * sizeof(float));
    dReactionFlags.upload(rxnFlags.data(), rxnFlags.size() * sizeof(uint8_t));
    dRxnVmOffsets.upload(vmOffsets.data(), vmOffsets.size() * sizeof(uint32_t));
    dRxnVmLens.upload(vmLens.data(), vmLens.size() * sizeof(uint32_t));
    dVmCode.upload(net.vmCode.data(), net.vmCode.size() * sizeof(BatchVmInstr));
    dReactantOffsets.upload(net.reactantOffsets.data(), net.reactantOffsets.size() * sizeof(uint32_t));
    dReactantSpecies.upload(net.reactantSpecies.data(), net.reactantSpecies.size() * sizeof(uint32_t));
    dReactantStoichOffsets.upload(net.reactantStoichOffsets.data(), net.reactantStoichOffsets.size() * sizeof(float));
    dReactChangeOffsets.upload(net.reactChangeOffsets.data(), net.reactChangeOffsets.size() * sizeof(uint32_t));
    dReactChangeSpecies.upload(net.reactChangeSpecies.data(), net.reactChangeSpecies.size() * sizeof(uint32_t));
    dProdChangeOffsets.upload(net.prodChangeOffsets.data(), net.prodChangeOffsets.size() * sizeof(uint32_t));
    dProdChangeSpecies.upload(net.prodChangeSpecies.data(), net.prodChangeSpecies.size() * sizeof(uint32_t));
    dObsOffsets.upload(net.obsOffsets.data(), net.obsOffsets.size() * sizeof(uint32_t));
    dObsSpecies.upload(net.obsSpecies.data(), net.obsSpecies.size() * sizeof(uint32_t));
    dObsWeights.upload(net.obsWeights.data(), net.obsWeights.size() * sizeof(float));
    dInitialSpecies.upload(net.initialSpecies.data(), net.initialSpecies.size() * sizeof(int32_t));
    dOutputTimes.upload(relOutputTimes.data(), timesBytes);
    checkCuda(cudaMemset(dErrorFlags.get(), 0, errorBytes), "cudaMemset errorFlags failed");
    checkCudaLast("device setup failed");
    const auto tEndH2D = std::chrono::high_resolution_clock::now();
    metrics.hostToDeviceTransferMs =
        std::chrono::duration<double, std::milli>(tEndH2D - tStartH2D).count();

    // Launch
    const auto tStartSim = std::chrono::high_resolution_clock::now();
    const unsigned int blockSize = 64;
    const unsigned int blocks = static_cast<unsigned int>((batchSize + blockSize - 1) / blockSize);
    cuda_batch_direct_ssa<<<blocks, blockSize>>>(
        params,
        static_cast<const float*>(dRateConstants.get()),
        static_cast<const unsigned int*>(dReactantOffsets.get()),
        static_cast<const unsigned int*>(dReactantSpecies.get()),
        static_cast<const float*>(dReactantStoichOffsets.get()),
        static_cast<const unsigned int*>(dReactChangeOffsets.get()),
        static_cast<const unsigned int*>(dReactChangeSpecies.get()),
        static_cast<const unsigned int*>(dProdChangeOffsets.get()),
        static_cast<const unsigned int*>(dProdChangeSpecies.get()),
        static_cast<const unsigned int*>(dObsOffsets.get()),
        static_cast<const unsigned int*>(dObsSpecies.get()),
        static_cast<const float*>(dObsWeights.get()),
        static_cast<const float*>(dOutputTimes.get()),
        static_cast<const int*>(dInitialSpecies.get()),
        static_cast<int*>(dStates.get()),
        static_cast<float*>(dObservables.get()),
        static_cast<unsigned int*>(dEventCounts.get()),
        static_cast<int*>(dSpeciesHistory.get()),
        static_cast<const uint8_t*>(dReactionFlags.get()),
        static_cast<const unsigned int*>(dRxnVmOffsets.get()),
        static_cast<const unsigned int*>(dRxnVmLens.get()),
        static_cast<const BatchVmInstr*>(dVmCode.get()),
        static_cast<unsigned int*>(dErrorFlags.get()));
    checkCudaLast("kernel launch failed");
    checkCuda(cudaDeviceSynchronize(), "kernel execution failed");
    std::vector<uint32_t> hErrorFlags(batchSize, 0u);
    dErrorFlags.download(hErrorFlags.data(), errorBytes);
    for (std::size_t b = 0; b < batchSize; ++b) {
        if (hErrorFlags[b] == 4u) {
            throw std::runtime_error(
                "CUDA backend: runtime functional rate species/observable count exceeded "
                "float32 exact integer range (2^24) in trajectory " +
                std::to_string(b) + "; falling back to CPU");
        }
        if (hErrorFlags[b] == 5u) {
            throw std::runtime_error(
                "CUDA backend: SSA time/progress stagnation or event budget exceeded in trajectory " +
                std::to_string(b) + " (reaction rate too stiff for GPU SSA)");
        }
        if (hErrorFlags[b] == 3u) {
            throw std::runtime_error(
                "CUDA backend: population overflowed int32 range in trajectory " +
                std::to_string(b) + "; falling back to CPU");
        }
        if (hErrorFlags[b] == 2u) {
            throw std::runtime_error(
                "CUDA backend: runtime propensity dynamic range exceeded float32 resolution in trajectory " +
                std::to_string(b) + "; falling back to CPU");
        }
        if (hErrorFlags[b] != 0u) {
            throw std::runtime_error(
                "CUDA backend: invalid/non-finite functional rate in trajectory " +
                std::to_string(b));
        }
    }
    const auto tEndSim = std::chrono::high_resolution_clock::now();
    metrics.simulationTimeMs =
        std::chrono::duration<double, std::milli>(tEndSim - tStartSim).count();

    // Device -> Host
    const auto tStartD2H = std::chrono::high_resolution_clock::now();
    metrics.trajectoryEventCounts.resize(batchSize);
    dEventCounts.download(metrics.trajectoryEventCounts.data(), eventBytes);

    metrics.finalSpecies.resize(batchSize * numSpecies);
    dStates.download(metrics.finalSpecies.data(), stateBytes);

    std::vector<float> allObs;
    if (obsBytes > 0) {
        allObs.resize(batchSize * numPoints * numObs);
        dObservables.download(allObs.data(), obsBytes);
        metrics.finalObservables.resize(batchSize * numObs, 0.0f);
        for (std::size_t b = 0; b < batchSize; ++b) {
            for (std::size_t g = 0; g < numObs; ++g) {
                metrics.finalObservables[b * numObs + g] =
                    allObs[b * numPoints * numObs + (numPoints - 1) * numObs + g];
            }
        }
    }
    const auto tEndD2H = std::chrono::high_resolution_clock::now();
    metrics.deviceToHostTransferMs =
        std::chrono::duration<double, std::milli>(tEndD2H - tStartD2H).count();

    const auto tEndTotal = std::chrono::high_resolution_clock::now();
    metrics.totalWallTimeMs =
        std::chrono::duration<double, std::milli>(tEndTotal - tStartTotal).count();

    uint64_t totalEvents = 0;
    for (uint32_t count : metrics.trajectoryEventCounts) {
        totalEvents += count;
    }
    metrics.totalEvents = totalEvents;

    metrics.trajectoriesPerSecSim = (metrics.simulationTimeMs > 0.0) ? (options.batchSize / (metrics.simulationTimeMs / 1000.0)) : 0.0;
    metrics.trajectoriesPerSecTotal = (metrics.totalWallTimeMs > 0.0) ? (options.batchSize / (metrics.totalWallTimeMs / 1000.0)) : 0.0;
    metrics.eventsPerSecSim = (metrics.simulationTimeMs > 0.0) ? (totalEvents / (metrics.simulationTimeMs / 1000.0)) : 0.0;
    metrics.eventsPerSecTotal = (metrics.totalWallTimeMs > 0.0) ? (totalEvents / (metrics.totalWallTimeMs / 1000.0)) : 0.0;

    metrics.observableMeans.resize(numPoints, std::vector<float>(numObs, 0.0f));
    metrics.observableStdDevs.resize(numPoints, std::vector<float>(numObs, 0.0f));

    // Read back the exact int32 device-side species history once and compute
    // both species and observable moments on the host in double precision with
    // centered Welford accumulation. This avoids float32 truncation of integer
    // species counts above 2^24 and eliminates catastrophic sumSq/N - mean^2
    // variance cancellation without altering device RNG state or draw order.
    std::vector<int32_t> allSpecies;
    if (speciesBytes > 0) {
        allSpecies.resize(speciesBytes / sizeof(int32_t));
        dSpeciesHistory.download(allSpecies.data(), speciesBytes);
        metrics.meanSpecies.assign(numPoints, std::vector<double>(numSpecies, 0.0));
        metrics.stdSpecies.assign(numPoints, std::vector<double>(numSpecies, 0.0));
        for (std::size_t step = 0; step < numPoints; ++step) {
            for (std::size_t s = 0; s < numSpecies; ++s) {
                RunningMoments moments;
                for (std::size_t b = 0; b < batchSize; ++b) {
                    const double value = static_cast<double>(
                        allSpecies[(b * numPoints + step) * numSpecies + s]);
                    moments.add(value);
                }
                metrics.meanSpecies[step][s] = moments.average();
                metrics.stdSpecies[step][s] = moments.standardDeviation();
            }
        }
    }

    std::vector<std::vector<double>> exactObsMeans(numPoints, std::vector<double>(numObs, 0.0));
    std::vector<std::vector<double>> exactObsStds(numPoints, std::vector<double>(numObs, 0.0));
    if (numObs > 0) {
        for (std::size_t step = 0; step < numPoints; ++step) {
            for (std::size_t g = 0; g < numObs; ++g) {
                RunningMoments moments;
                const uint32_t oStart = net.obsOffsets[g];
                const uint32_t oEnd = net.obsOffsets[g + 1];
                for (std::size_t b = 0; b < batchSize; ++b) {
                    double val = 0.0;
                    if (speciesBytes > 0) {
                        const std::size_t rowBase = (b * numPoints + step) * numSpecies;
                        for (uint32_t i = oStart; i < oEnd; ++i) {
                            val += static_cast<double>(net.obsWeights[i]) *
                                   static_cast<double>(allSpecies[rowBase + net.obsSpecies[i]]);
                        }
                    }
                    moments.add(val);
                }
                const double mean = moments.average();
                const double stdDev = moments.standardDeviation();
                exactObsMeans[step][g] = mean;
                exactObsStds[step][g] = stdDev;
                metrics.observableMeans[step][g] = static_cast<float>(mean);
                metrics.observableStdDevs[step][g] = static_cast<float>(stdDev);
            }
        }
        if (speciesBytes > 0 && !metrics.finalSpecies.empty()) {
            metrics.finalObservables.resize(batchSize * numObs, 0.0f);
            for (std::size_t b = 0; b < batchSize; ++b) {
                const std::size_t spBase = b * numSpecies;
                for (std::size_t g = 0; g < numObs; ++g) {
                    double val = 0.0;
                    for (uint32_t i = net.obsOffsets[g]; i < net.obsOffsets[g + 1]; ++i) {
                        val += static_cast<double>(net.obsWeights[i]) *
                               static_cast<double>(metrics.finalSpecies[spBase + net.obsSpecies[i]]);
                    }
                    metrics.finalObservables[b * numObs + g] = static_cast<float>(val);
                }
            }
        }
    }
    detail::fillDoubleFields(metrics);
    if (numObs > 0) {
        metrics.meanObservables = std::move(exactObsMeans);
        metrics.stdObservables = std::move(exactObsStds);
    }
    return metrics;
}

} // anonymous namespace

GpuBackendProbe probeCudaBackend() {
    GpuBackendProbe probe;
    int deviceCount = 0;
    const cudaError_t status = cudaGetDeviceCount(&deviceCount);
    if (status != cudaSuccess) {
        probe.failure = std::string("CUDA runtime error: ") + cudaErrorText(status);
        return probe;
    }
    if (deviceCount == 0) {
        probe.failure = "no CUDA device available on this system";
        return probe;
    }
    cudaDeviceProp props{};
    if (cudaGetDeviceProperties(&props, 0) != cudaSuccess) {
        probe.failure = "CUDA device present but its properties could not be read";
        return probe;
    }
    probe.device = props.name;
    return probe;
}

std::unique_ptr<GpuSsaBackend> makeCudaSsaBackend(const FlattenedReactionNetwork& net) {
    return std::make_unique<CudaSsaBackend>(net);
}

} // namespace bng::engine

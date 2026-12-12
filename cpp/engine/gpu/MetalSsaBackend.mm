// Apple Metal backend for the batched direct-SSA kernel.
//
// One compute thread runs one trajectory. The MSL kernel below is the
// reference implementation of the algorithm: the CUDA backend ports it
// statement for statement, including the PCG32 seeding and draw order.
//
// The two accelerators do NOT produce identical trajectories for a given seed,
// and that is a property of floating point rather than of either port. Both
// toolchains contract fused multiply-adds independently, and reaction
// selection accumulates `cum += propensity(r)` in reaction order, so a single
// differing contraction changes which reaction fires and the trajectories
// diverge from that point on. `logf` may also lower to a different library
// than the shading-language `log`.
//
// What IS shared is the seeded state and the draw ORDER. Cross-backend
// agreement is therefore a statistical question, validated against a
// closed-form reference -- never a bit-identity comparison.

#include "engine/gpu/GpuSsaBackend.hpp"

#import <Metal/Metal.h>
#import <Foundation/Foundation.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

namespace bng::engine {

static const char* kMetalSsaShaderSource = R"(#include <metal_stdlib>
using namespace metal;

struct PCG32 {
    ulong state;
    ulong inc;
    void init(ulong initstate, ulong initseq) {
        state = 0ULL;
        inc = (initseq << 1ULL) | 1ULL;
        step();
        state += initstate;
        step();
    }
    void step() {
        state = state * 6364136223846793005ULL + inc;
    }
    uint next_u32() {
        ulong oldstate = state;
        step();
        ulong xorshifted = ((oldstate >> 18u) ^ oldstate) >> 27u;
        uint rot = (uint)(oldstate >> 59u);
        return ((uint)xorshifted >> rot) | ((uint)xorshifted << ((-rot) & 31u));
    }
    float next_float01() {
        uint v = next_u32();
        return ((float)(v >> 8) + 1.0f) / 16777218.0f;
    }
};

struct SimParams {
    uint numSpecies;
    uint numReactions;
    uint numObservables;
    uint numOutputPoints;
    uint batchSize;
    uint maxSimSteps;
    float tStart;
    float tEnd;
    ulong baseSeed;
    uint hasFunctional;
    uint maxSimStepsSpecified;
};

struct BatchVmInstr {
    uchar op;
    uchar pad0;
    ushort pad1;
    uint index;
    float value;
};

struct TrajectoryContext {
    uint trajId;
    constant SimParams& params;
    constant float* rateConstants;
    constant uchar* reactionFlags;
    constant uint* rxnVmOffsets;
    constant uint* rxnVmLens;
    constant BatchVmInstr* vmCode;
    constant uint* reactantOffsets;
    constant uint* reactantSpecies;
    constant float* reactantStoichOffsets;
    constant uint* reactChangeOffsets;
    constant uint* reactChangeSpecies;
    constant uint* prodChangeOffsets;
    constant uint* prodChangeSpecies;
    constant uint* obsOffsets;
    constant uint* obsSpecies;
    constant float* obsWeights;
    constant float* outputTimes;
    device int* y;
    device float* trajectoryObservables;
    device uint* trajectoryEventCounts;
    device int* trajectorySpecies;
    device uint* errorFlags;
    int local_y[64];
    float obsCache[64];

    int get_pop(uint s) {
        return (params.numSpecies <= 64) ? local_y[s] : y[s];
    }

    float eval_obs(uint g) {
        float sum = 0.0f;
        uint start = obsOffsets[g];
        uint end = obsOffsets[g + 1];
        for (uint i = start; i < end; ++i) {
            sum += obsWeights[i] * (float)get_pop(obsSpecies[i]);
        }
        return sum;
    }

    float eval_obs_checked(uint g, thread bool& precisionOk) {
        float sum_hi = 0.0f;
        float sum_lo = 0.0f;
        uint start = obsOffsets[g];
        uint end = obsOffsets[g + 1];
        for (uint i = start; i < end; ++i) {
            int pop = get_pop(obsSpecies[i]);
            if (pop > 16777216 || pop < -16777216) {
                precisionOk = false;
                return 0.0f;
            }
            float term = obsWeights[i] * (float)pop;
            float s1 = sum_hi + term;
            float v1 = s1 - sum_hi;
            float e1 = (sum_hi - (s1 - v1)) + (term - v1) + sum_lo;
            sum_hi = s1 + e1;
            sum_lo = e1 - (sum_hi - s1);
        }
        if (!isfinite(sum_hi) || fabs(sum_hi) > 16777216.0f ||
            (fabs(sum_hi) == 16777216.0f && sum_lo != 0.0f)) {
            precisionOk = false;
            return 0.0f;
        }
        return sum_hi + sum_lo;
    }

    bool refresh_obs_cache() {
        bool precisionOk = true;
        uint limit = (params.numObservables < 64u) ? params.numObservables : 64u;
        for (uint g = 0; g < limit; ++g) {
            obsCache[g] = eval_obs_checked(g, precisionOk);
            if (!precisionOk) return false;
        }
        return true;
    }

    float eval_vm(uint vmOffset, uint vmLen, thread bool& ok, thread bool& precisionOk) {
        float stack[32];
        uint top = 0u;
        uint pc = 0u;
        while (pc < vmLen) {
            const BatchVmInstr ins = vmCode[vmOffset + pc++];
            const uchar op = ins.op;
            if (op == 0u) {
                stack[top++] = ins.value;
            } else if (op == 1u) {
                if (ins.index < 64u) {
                    stack[top++] = obsCache[ins.index];
                } else {
                    float ov = eval_obs_checked(ins.index, precisionOk);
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
                float b = stack[--top];
                float a = stack[top - 1u];
                if (a < 0.0f) {
                    float rb = rint(b);
                    if (b == rb) {
                        float mag = pow(-a, b);
                        bool isOdd = (fabs(rb) < 16777216.0f) && ((((long)rb) & 1L) != 0L);
                        stack[top - 1u] = isOdd ? -mag : mag;
                    } else {
                        stack[top - 1u] = pow(a, b);
                    }
                } else {
                    stack[top - 1u] = pow(a, b);
                }
            } else if (op == 7u) {
                stack[top - 1u] = -stack[top - 1u];
            } else if (op == 8u) {
                stack[top - 1u] = exp(stack[top - 1u]);
            } else if (op == 9u) {
                stack[top - 1u] = log(stack[top - 1u]);
            } else if (op == 10u) {
                stack[top - 1u] = sqrt(stack[top - 1u]);
            } else if (op == 11u) {
                stack[top - 1u] = sin(stack[top - 1u]);
            } else if (op == 12u) {
                stack[top - 1u] = cos(stack[top - 1u]);
            } else if (op == 13u) {
                stack[top - 1u] = tan(stack[top - 1u]);
            } else if (op == 14u) {
                stack[top - 1u] = fabs(stack[top - 1u]);
            } else if (op == 15u) {
                float b = stack[--top];
                float a = stack[top - 1u];
                if (!isfinite(a) || !isfinite(b)) { ok = false; return 0.0f; }
                stack[top - 1u] = min(a, b);
            } else if (op == 16u) {
                float b = stack[--top];
                float a = stack[top - 1u];
                if (!isfinite(a) || !isfinite(b)) { ok = false; return 0.0f; }
                stack[top - 1u] = max(a, b);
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
                int pop = get_pop(ins.index);
                if (pop > 16777216 || pop < -16777216) {
                    precisionOk = false;
                    return 0.0f;
                }
                stack[top++] = max(0.0f, (float)pop - ins.value);
            } else {
                ok = false;
                return 0.0f;
            }
        }
        if (top != 1u || !isfinite(stack[0])) {
            ok = false;
            return 0.0f;
        }
        return max(0.0f, stack[0]);
    }

    float compute_prop(uint r, thread bool& ok, thread bool& precisionOk) {
        const uchar flags = reactionFlags[r];
        float prop = rateConstants[r];
        if ((flags & 2u) != 0u) {
            prop = eval_vm(rxnVmOffsets[r], rxnVmLens[r], ok, precisionOk);
            if (!ok || !precisionOk) return 0.0f;
        }
        uint rStart = reactantOffsets[r];
        uint rEnd = reactantOffsets[r + 1];
        if ((flags & 1u) != 0u) {
            for (uint i = rStart; i < rEnd; ++i) {
                int pop = get_pop(reactantSpecies[i]);
                if ((float)pop <= reactantStoichOffsets[i]) return 0.0f;
            }
            return prop;
        }
        for (uint i = rStart; i < rEnd; ++i) {
            int pop = get_pop(reactantSpecies[i]);
            float offset = reactantStoichOffsets[i];
            float eff = max(0.0f, (float)pop - offset);
            prop *= eff;
        }
        return prop;
    }

    void recordSpecies(uint timeIdx) {
        device int* speciesOut = trajectorySpecies +
            ((ulong)trajId * (ulong)params.numOutputPoints + (ulong)timeIdx) *
                (ulong)params.numSpecies;
        for (uint s = 0; s < params.numSpecies; ++s) {
            speciesOut[s] = (params.numSpecies <= 64) ? local_y[s] : y[s];
        }
    }

    void recordObservables(uint timeIdx) {
        // The species grid is part of the common result contract even for
        // models without observables, so it is recorded on every output point.
        recordSpecies(timeIdx);
        if (params.numObservables == 0) return;
        device float* obsOut = trajectoryObservables +
            ((ulong)trajId * (ulong)params.numOutputPoints + (ulong)timeIdx) *
                (ulong)params.numObservables;
        for (uint g = 0; g < params.numObservables; ++g) {
            obsOut[g] = eval_obs(g);
        }
    }

    void run(constant int* initialSpecies) {
        if (params.numSpecies <= 64) {
            for (uint s = 0; s < params.numSpecies; ++s) {
                local_y[s] = initialSpecies[s];
            }
        } else {
            for (uint s = 0; s < params.numSpecies; ++s) {
                y[s] = initialSpecies[s];
            }
        }

        PCG32 rng;
        rng.init(123456789ULL + params.baseSeed, (ulong)trajId);

        // Relative elapsed time in [0, duration] accumulated in double-float
        // (Knuth twoSum) so large tStart offsets and small tau steps never
        // suffer float32 clock stall or time dilation.
        const float duration = params.tEnd;
        const float stepDt = (params.numOutputPoints > 1u)
            ? (duration / (float)(params.numOutputPoints - 1u))
            : duration;
        const float timeTol = min(16.0f * 1.1920929e-7f * duration, 1e-3f * stepDt);
        const float kFltMax = 3.402823466e+38f;

        float t_hi = 0.0f;
        float t_lo = 0.0f;
        uint nextOutputTime = 0;
        uint ssaStepCount = 0;
        uint stagnantTimeSteps = 0;
        uint stagnantProgressWindows = 0;
        float lastProgressT = 0.0f;
        const bool hasExplicitStepCap =
            (params.maxSimStepsSpecified != 0u || params.maxSimSteps > 0u);
        const uint kDefaultGpuMaxSimSteps = 50000000u;

        // Initial state output
        while (nextOutputTime < params.numOutputPoints && outputTimes[nextOutputTime] <= (t_hi + t_lo) + timeTol) {
            recordObservables(nextOutputTime);
            ++nextOutputTime;
        }

        // Direct SSA Main Loop
        while ((t_hi + t_lo) < duration) {
            while (nextOutputTime < params.numOutputPoints && outputTimes[nextOutputTime] <= (t_hi + t_lo) + timeTol) {
                recordObservables(nextOutputTime);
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

            if (params.hasFunctional != 0u) {
                if (!refresh_obs_cache()) {
                    errorFlags[trajId] = 4u;
                    trajectoryEventCounts[trajId] = ssaStepCount;
                    return;
                }
            }

            // Pass 1: compute total propensity using double-float summation
            // and guard float32 dynamic range so slow channels are never starved.
            bool ok = true;
            bool precisionOk = true;
            float tot_hi = 0.0f;
            float tot_lo = 0.0f;
            float minPosProp = kFltMax;
            for (uint r = 0; r < params.numReactions; ++r) {
                float p = compute_prop(r, ok, precisionOk);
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
                    if (p < minPosProp) minPosProp = p;
                    float s1 = tot_hi + p;
                    float v1 = s1 - tot_hi;
                    float e1 = (tot_hi - (s1 - v1)) + (p - v1) + tot_lo;
                    tot_hi = s1 + e1;
                    tot_lo = e1 - (tot_hi - s1);
                }
            }
            float totalPropensity = tot_hi + tot_lo;
            if (!isfinite(totalPropensity) ||
                (minPosProp < kFltMax && totalPropensity > minPosProp * 1e5f)) {
                errorFlags[trajId] = 2u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }

            if (totalPropensity <= 0.0f) {
                t_hi = duration;
                t_lo = 0.0f;
                break;
            }

            float r1 = rng.next_float01();
            float tau = -log(r1) / totalPropensity;
            if (!isfinite(tau) || tau < 0.0f) {
                errorFlags[trajId] = 2u;
                trajectoryEventCounts[trajId] = ssaStepCount;
                return;
            }

            float next_s = t_hi + tau;
            float next_v = next_s - t_hi;
            float next_e = (t_hi - (next_s - next_v)) + (tau - next_v) + t_lo;
            float next_hi = next_s + next_e;
            float next_lo = next_e - (next_hi - next_s);
            float eventTime = next_hi + next_lo;

            if (eventTime > duration) {
                t_hi = duration;
                t_lo = 0.0f;
                break;
            }

            if (next_hi == t_hi && next_lo == t_lo) {
                if (++stagnantTimeSteps >= 1024u) {
                    errorFlags[trajId] = 5u;
                    trajectoryEventCounts[trajId] = ssaStepCount;
                    return;
                }
            } else {
                stagnantTimeSteps = 0u;
            }
            if (!hasExplicitStepCap && ssaStepCount > 0u && (ssaStepCount & 0xFFFFu) == 0u) {
                float progress = eventTime - lastProgressT;
                lastProgressT = eventTime;
                if (progress <= 0.0f || (duration > 0.0f && progress < duration * 1e-10f)) {
                    if (++stagnantProgressWindows >= 8u) {
                        errorFlags[trajId] = 5u;
                        trajectoryEventCounts[trajId] = ssaStepCount;
                        return;
                    }
                } else {
                    stagnantProgressWindows = 0u;
                }
            }

            while (nextOutputTime < params.numOutputPoints && outputTimes[nextOutputTime] < eventTime - timeTol) {
                recordObservables(nextOutputTime);
                ++nextOutputTime;
            }

            t_hi = next_hi;
            t_lo = next_lo;

            // Pass 2: reaction selection
            float r2 = rng.next_float01();
            float target = r2 * totalPropensity;
            float cum_hi = 0.0f;
            float cum_lo = 0.0f;
            uint selected = params.numReactions;
            uint lastPositive = params.numReactions;
            for (uint r = 0; r < params.numReactions; ++r) {
                float p = compute_prop(r, ok, precisionOk);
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
                    float cs = cum_hi + p;
                    float cv = cs - cum_hi;
                    float ce = (cum_hi - (cs - cv)) + (p - cv) + cum_lo;
                    cum_hi = cs + ce;
                    cum_lo = ce - (cum_hi - cs);
                    if ((cum_hi + cum_lo) >= target) {
                        selected = r;
                        break;
                    }
                }
            }
            if (selected == params.numReactions) {
                selected = lastPositive;
            }
            if (selected >= params.numReactions) {
                t_hi = duration;
                t_lo = 0.0f;
                break;
            }

            // Fire reaction
            uint rcStart = reactChangeOffsets[selected];
            uint rcEnd = reactChangeOffsets[selected + 1];
            if (params.numSpecies <= 64) {
                for (uint i = rcStart; i < rcEnd; ++i) {
                    uint s = reactChangeSpecies[i];
                    if (local_y[s] > 0) local_y[s] -= 1;
                }
            } else {
                for (uint i = rcStart; i < rcEnd; ++i) {
                    uint s = reactChangeSpecies[i];
                    if (y[s] > 0) y[s] -= 1;
                }
            }

            uint pcStart = prodChangeOffsets[selected];
            uint pcEnd = prodChangeOffsets[selected + 1];
            if (params.numSpecies <= 64) {
                for (uint i = pcStart; i < pcEnd; ++i) {
                    uint s = prodChangeSpecies[i];
                    if (local_y[s] >= 2147483647) {
                        errorFlags[trajId] = 3u;
                        trajectoryEventCounts[trajId] = ssaStepCount;
                        return;
                    }
                    local_y[s] += 1;
                }
            } else {
                for (uint i = pcStart; i < pcEnd; ++i) {
                    uint s = prodChangeSpecies[i];
                    if (y[s] >= 2147483647) {
                        errorFlags[trajId] = 3u;
                        trajectoryEventCounts[trajId] = ssaStepCount;
                        return;
                    }
                    y[s] += 1;
                }
            }

            ++ssaStepCount;

            while (nextOutputTime < params.numOutputPoints && outputTimes[nextOutputTime] <= (t_hi + t_lo) + timeTol) {
                recordObservables(nextOutputTime);
                ++nextOutputTime;
            }
        }

        // Fill remaining output points through tEnd
        while (nextOutputTime < params.numOutputPoints) {
            recordObservables(nextOutputTime);
            ++nextOutputTime;
        }

        // Store final state back if using registers
        if (params.numSpecies <= 64) {
            for (uint s = 0; s < params.numSpecies; ++s) {
                y[s] = local_y[s];
            }
        }

        trajectoryEventCounts[trajId] = ssaStepCount;
    }
};

kernel void metal_batch_direct_ssa(
    constant SimParams& params [[buffer(0)]],
    constant float* rateConstants [[buffer(1)]],
    constant uint* reactantOffsets [[buffer(2)]],
    constant uint* reactantSpecies [[buffer(3)]],
    constant float* reactantStoichOffsets [[buffer(4)]],
    constant uint* reactChangeOffsets [[buffer(5)]],
    constant uint* reactChangeSpecies [[buffer(6)]],
    constant uint* prodChangeOffsets [[buffer(7)]],
    constant uint* prodChangeSpecies [[buffer(8)]],
    constant uint* obsOffsets [[buffer(9)]],
    constant uint* obsSpecies [[buffer(10)]],
    constant float* obsWeights [[buffer(11)]],
    constant float* outputTimes [[buffer(12)]],
    constant int* initialSpecies [[buffer(13)]],
    device int* trajectoryStates [[buffer(14)]],
    device float* trajectoryObservables [[buffer(15)]],
    device uint* trajectoryEventCounts [[buffer(16)]],
    device int* trajectorySpecies [[buffer(17)]],
    constant uchar* reactionFlags [[buffer(18)]],
    constant uint* rxnVmOffsets [[buffer(19)]],
    constant uint* rxnVmLens [[buffer(20)]],
    constant BatchVmInstr* vmCode [[buffer(21)]],
    device uint* errorFlags [[buffer(22)]],
    uint trajId [[thread_position_in_grid]])
{
    if (trajId >= params.batchSize) return;

    device int* y = trajectoryStates + ((ulong)trajId * (ulong)params.numSpecies);
    TrajectoryContext ctx{
        trajId, params, rateConstants, reactionFlags, rxnVmOffsets, rxnVmLens, vmCode,
        reactantOffsets, reactantSpecies, reactantStoichOffsets,
        reactChangeOffsets, reactChangeSpecies, prodChangeOffsets, prodChangeSpecies,
        obsOffsets, obsSpecies, obsWeights, outputTimes, y, trajectoryObservables, trajectoryEventCounts,
        trajectorySpecies, errorFlags, {}, {}
    };
    ctx.run(initialSpecies);
}
)";

namespace {

std::size_t checkedBufferBytes(std::size_t count, std::size_t itemSize) {
    if (count != 0 && itemSize > std::numeric_limits<std::size_t>::max() / count)
        throw std::runtime_error("Metal backend: batch output buffer size overflow");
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

template <typename T>
class ObjCOwned {
public:
    ObjCOwned() noexcept = default;
    explicit ObjCOwned(T obj) noexcept : obj_(obj) {}
    ~ObjCOwned() { reset(); }

    ObjCOwned(const ObjCOwned&) = delete;
    ObjCOwned& operator=(const ObjCOwned&) = delete;

    ObjCOwned(ObjCOwned&& other) noexcept : obj_(other.obj_) {
        other.obj_ = nil;
    }
    ObjCOwned& operator=(ObjCOwned&& other) noexcept {
        if (this != &other) {
            reset();
            obj_ = other.obj_;
            other.obj_ = nil;
        }
        return *this;
    }

    void reset(T obj = nil) noexcept {
#if !__has_feature(objc_arc)
        if (obj_ != nil) {
            [obj_ release];
        }
#endif
        obj_ = obj;
    }

    T get() const noexcept { return obj_; }
    explicit operator bool() const noexcept { return obj_ != nil; }

private:
    T obj_ = nil;
};

struct MetalSimulatorImpl {
    ObjCOwned<id<MTLDevice>> device;
    ObjCOwned<id<MTLCommandQueue>> commandQueue;
    ObjCOwned<id<MTLComputePipelineState>> pipelineState;

    // GPU buffers holding the network structure
    ObjCOwned<id<MTLBuffer>> bufRateConstants;
    ObjCOwned<id<MTLBuffer>> bufReactionFlags;
    ObjCOwned<id<MTLBuffer>> bufRxnVmOffsets;
    ObjCOwned<id<MTLBuffer>> bufRxnVmLens;
    ObjCOwned<id<MTLBuffer>> bufVmCode;
    ObjCOwned<id<MTLBuffer>> bufReactantOffsets;
    ObjCOwned<id<MTLBuffer>> bufReactantSpecies;
    ObjCOwned<id<MTLBuffer>> bufReactantStoichOffsets;
    ObjCOwned<id<MTLBuffer>> bufReactChangeOffsets;
    ObjCOwned<id<MTLBuffer>> bufReactChangeSpecies;
    ObjCOwned<id<MTLBuffer>> bufProdChangeOffsets;
    ObjCOwned<id<MTLBuffer>> bufProdChangeSpecies;
    ObjCOwned<id<MTLBuffer>> bufObsOffsets;
    ObjCOwned<id<MTLBuffer>> bufObsSpecies;
    ObjCOwned<id<MTLBuffer>> bufObsWeights;
    ObjCOwned<id<MTLBuffer>> bufInitialSpecies;

    FlattenedReactionNetwork flatNet;
    double modelPrepTimeMs = 0.0;
    std::size_t staticMemoryBytes = 0;

    explicit MetalSimulatorImpl(const FlattenedReactionNetwork& fn) : flatNet(fn) {
        const auto t0 = std::chrono::high_resolution_clock::now();
        @autoreleasepool {
            device.reset(MTLCreateSystemDefaultDevice());
            if (!device) {
                throw std::runtime_error("Metal backend: no Metal device available on this system.");
            }
            commandQueue.reset([device.get() newCommandQueue]);
            if (!commandQueue) {
                throw std::runtime_error("Metal backend: failed to create command queue.");
            }

            NSError* error = nil;
            NSString* src = [NSString stringWithUTF8String:kMetalSsaShaderSource];
            ObjCOwned<MTLCompileOptions*> compileOpts([[MTLCompileOptions alloc] init]);
#if defined(__MAC_15_0) && __MAC_OS_X_VERSION_MAX_ALLOWED >= __MAC_15_0
            if (@available(macOS 15.0, *)) {
                compileOpts.get().mathMode = MTLMathModeSafe;
            } else
#endif
            {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
                compileOpts.get().fastMathEnabled = NO;
#pragma clang diagnostic pop
            }
            ObjCOwned<id<MTLLibrary>> library(
                [device.get() newLibraryWithSource:src options:compileOpts.get() error:&error]);
            if (!library) {
                std::string errStr = error ? [[error localizedDescription] UTF8String] : "Unknown error";
                throw std::runtime_error("Metal backend: shader compile error: " + errStr);
            }

            ObjCOwned<id<MTLFunction>> kernel(
                [library.get() newFunctionWithName:@"metal_batch_direct_ssa"]);
            if (!kernel) {
                throw std::runtime_error("Metal backend: kernel entry point 'metal_batch_direct_ssa' not found.");
            }
            pipelineState.reset(
                [device.get() newComputePipelineStateWithFunction:kernel.get() error:&error]);
            if (!pipelineState) {
                std::string errStr = error ? [[error localizedDescription] UTF8String] : "Unknown error";
                throw std::runtime_error("Metal backend: pipeline state error: " + errStr);
            }

            auto makeBuf = [&](const void* data, std::size_t bytes) -> ObjCOwned<id<MTLBuffer>> {
                if (bytes == 0 || data == nullptr) {
                    staticMemoryBytes += sizeof(uint32_t);
                    return ObjCOwned<id<MTLBuffer>>(
                        [device.get() newBufferWithLength:sizeof(uint32_t) options:MTLResourceStorageModeShared]);
                }
                staticMemoryBytes += bytes;
                return ObjCOwned<id<MTLBuffer>>(
                    [device.get() newBufferWithBytes:data length:bytes options:MTLResourceStorageModeShared]);
            };

            std::vector<uint8_t> rxnFlags = flatNet.reactionFlags;
            if (rxnFlags.size() < flatNet.numReactions) {
                rxnFlags.resize(flatNet.numReactions, 0u);
            }
            std::vector<uint32_t> vmOffsets = flatNet.rxnVmOffsets;
            if (vmOffsets.size() < flatNet.numReactions) {
                vmOffsets.resize(flatNet.numReactions, 0u);
            }
            std::vector<uint32_t> vmLens = flatNet.rxnVmLens;
            if (vmLens.size() < flatNet.numReactions) {
                vmLens.resize(flatNet.numReactions, 0u);
            }

            bufRateConstants = makeBuf(flatNet.rateConstants.data(), flatNet.rateConstants.size() * sizeof(float));
            bufReactionFlags = makeBuf(rxnFlags.data(), rxnFlags.size() * sizeof(uint8_t));
            bufRxnVmOffsets = makeBuf(vmOffsets.data(), vmOffsets.size() * sizeof(uint32_t));
            bufRxnVmLens = makeBuf(vmLens.data(), vmLens.size() * sizeof(uint32_t));
            bufVmCode = makeBuf(flatNet.vmCode.data(), flatNet.vmCode.size() * sizeof(BatchVmInstr));
            bufReactantOffsets = makeBuf(flatNet.reactantOffsets.data(), flatNet.reactantOffsets.size() * sizeof(uint32_t));
            bufReactantSpecies = makeBuf(flatNet.reactantSpecies.data(), flatNet.reactantSpecies.size() * sizeof(uint32_t));
            bufReactantStoichOffsets = makeBuf(flatNet.reactantStoichOffsets.data(), flatNet.reactantStoichOffsets.size() * sizeof(float));
            bufReactChangeOffsets = makeBuf(flatNet.reactChangeOffsets.data(), flatNet.reactChangeOffsets.size() * sizeof(uint32_t));
            bufReactChangeSpecies = makeBuf(flatNet.reactChangeSpecies.data(), flatNet.reactChangeSpecies.size() * sizeof(uint32_t));
            bufProdChangeOffsets = makeBuf(flatNet.prodChangeOffsets.data(), flatNet.prodChangeOffsets.size() * sizeof(uint32_t));
            bufProdChangeSpecies = makeBuf(flatNet.prodChangeSpecies.data(), flatNet.prodChangeSpecies.size() * sizeof(uint32_t));
            bufObsOffsets = makeBuf(flatNet.obsOffsets.data(), flatNet.obsOffsets.size() * sizeof(uint32_t));
            bufObsSpecies = makeBuf(flatNet.obsSpecies.data(), flatNet.obsSpecies.size() * sizeof(uint32_t));
            bufObsWeights = makeBuf(flatNet.obsWeights.data(), flatNet.obsWeights.size() * sizeof(float));
            bufInitialSpecies = makeBuf(flatNet.initialSpecies.data(), flatNet.initialSpecies.size() * sizeof(int32_t));
        }
        const auto t1 = std::chrono::high_resolution_clock::now();
        modelPrepTimeMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    }
};

class MetalSsaBackend final : public GpuSsaBackend {
public:
    explicit MetalSsaBackend(const FlattenedReactionNetwork& net)
        : net_(net), impl_(std::make_unique<MetalSimulatorImpl>(net)) {}

    const char* name() const noexcept override { return "metal"; }

    BatchSsaMetrics simulate(const FlattenedReactionNetwork& net,
                             const BatchSsaOptions& options) override {
        if (&net != &net_) {
            throw std::runtime_error(
                "Metal backend: simulate() was given a different network than the "
                "one this backend was constructed with");
        }
        return run(options);
    }

private:
    BatchSsaMetrics run(const BatchSsaOptions& options);

    std::unique_ptr<MetalSimulatorImpl> impl_;
    const FlattenedReactionNetwork& net_;
};

BatchSsaMetrics MetalSsaBackend::run(const BatchSsaOptions& options) {
    if (options.batchSize == 0 || options.batchSize > UINT32_MAX) {
        throw std::runtime_error("Metal backend: batch_size must be in [1, UINT32_MAX]");
    }
    if (options.nSteps <= 0 || static_cast<uint64_t>(options.nSteps) + 1 > UINT32_MAX) {
        throw std::runtime_error("Metal backend: n_steps must be positive and within uint32 range");
    }
    if (!std::isfinite(options.tStart) || !std::isfinite(options.tEnd) ||
        options.tEnd < options.tStart) {
        throw std::runtime_error(
            "Metal backend: simulation interval must be finite with tEnd >= tStart");
    }
    if (options.maxSimSteps > UINT32_MAX) {
        throw std::runtime_error("Metal backend: max_sim_steps exceeds uint32 range");
    }

    const auto tStartTotal = std::chrono::high_resolution_clock::now();

    const double duration = options.tEnd - options.tStart;
    const float durationF32 = static_cast<float>(duration);
    if (duration > 0.0 && (!std::isfinite(durationF32) || durationF32 <= 0.0f)) {
        throw std::runtime_error(
            "Metal backend: simulation duration outside float32 normal range; falling back to CPU");
    }

    // Host pre-check: guard against extreme initial propensity dynamic range
    // exceeding float32 / 24-bit RNG selection resolution (> 1e5), and fail
    // closed to CPU when functional VM rates operate on populations > 2^24.
    {
        if (impl_->flatNet.hasFunctional) {
            constexpr int32_t kMaxExactFloat32Int = 16777216;
            for (uint32_t s = 0; s < impl_->flatNet.numSpecies; ++s) {
                if (impl_->flatNet.initialSpecies[s] > kMaxExactFloat32Int ||
                    impl_->flatNet.initialSpecies[s] < -kMaxExactFloat32Int) {
                    throw std::runtime_error(
                        "Metal backend: functional rate with species count exceeding float32 "
                        "exact integer range (2^24); falling back to CPU");
                }
            }
            for (uint32_t g = 0; g < impl_->flatNet.numObservables; ++g) {
                double obsVal = 0.0;
                for (uint32_t i = impl_->flatNet.obsOffsets[g];
                     i < impl_->flatNet.obsOffsets[g + 1]; ++i) {
                    obsVal += static_cast<double>(impl_->flatNet.obsWeights[i]) *
                              static_cast<double>(impl_->flatNet.initialSpecies[impl_->flatNet.obsSpecies[i]]);
                }
                if (!std::isfinite(obsVal) || std::abs(obsVal) > 16777216.0) {
                    throw std::runtime_error(
                        "Metal backend: functional rate with observable value exceeding float32 "
                        "exact integer range (2^24); falling back to CPU");
                }
            }
        }
        double initSumProp = 0.0;
        double initMinPosProp = std::numeric_limits<double>::infinity();
        for (uint32_t r = 0; r < impl_->flatNet.numReactions; ++r) {
            const uint8_t flags = (r < impl_->flatNet.reactionFlags.size())
                ? impl_->flatNet.reactionFlags[r] : 0u;
            if ((flags & kBatchRxnFlagFunctional) != 0u) continue;
            double prop = static_cast<double>(impl_->flatNet.rateConstants[r]);
            const uint32_t rStart = impl_->flatNet.reactantOffsets[r];
            const uint32_t rEnd = impl_->flatNet.reactantOffsets[r + 1];
            if ((flags & kBatchRxnFlagAbsoluteFlux) != 0u) {
                for (uint32_t i = rStart; i < rEnd; ++i) {
                    const double pop = static_cast<double>(
                        impl_->flatNet.initialSpecies[impl_->flatNet.reactantSpecies[i]]);
                    if (pop <= static_cast<double>(impl_->flatNet.reactantStoichOffsets[i])) {
                        prop = 0.0;
                        break;
                    }
                }
            } else {
                for (uint32_t i = rStart; i < rEnd; ++i) {
                    const double pop = static_cast<double>(
                        impl_->flatNet.initialSpecies[impl_->flatNet.reactantSpecies[i]]);
                    const double eff = std::max(
                        0.0, pop - static_cast<double>(impl_->flatNet.reactantStoichOffsets[i]));
                    prop *= eff;
                }
            }
            if (!std::isfinite(prop)) {
                throw std::runtime_error(
                    "Metal backend: initial propensity overflows float32; falling back to CPU");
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
                "Metal backend: propensity dynamic range exceeds float32 resolution; falling back to CPU");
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
    metrics.modelPrepTimeMs = impl_->modelPrepTimeMs;
    metrics.observableNames = impl_->flatNet.observableNames;

    const uint32_t numPoints = static_cast<uint32_t>(options.nSteps) + 1;
    const uint32_t numSpecies = impl_->flatNet.numSpecies;
    const uint32_t numObs = impl_->flatNet.numObservables;
    const uint32_t batchSize = static_cast<uint32_t>(options.batchSize);

    // Shift GPU clock to relative elapsed time [0, duration] while keeping
    // double-precision absolute output timestamps on the host.
    std::vector<float> h_outputTimes = detail::batchOutputTimes(options);
    metrics.timePoints = h_outputTimes;
    metrics.timePointsDouble.resize(numPoints);
    std::vector<float> h_relOutputTimes(numPoints, 0.0f);
    const double stepDouble = (options.nSteps > 0)
        ? (duration / static_cast<double>(options.nSteps))
        : 0.0;
    for (uint32_t i = 0; i < numPoints; ++i) {
        const double rel = static_cast<double>(i) * stepDouble;
        metrics.timePointsDouble[i] = options.tStart + rel;
        h_relOutputTimes[i] = static_cast<float>(rel);
        if (duration > 0.0 && i > 0 && h_relOutputTimes[i] <= h_relOutputTimes[i - 1]) {
            throw std::runtime_error(
                "Metal backend: output time step underflows float32 resolution; falling back to CPU");
        }
    }

    GpuSimParams params;
    params.numSpecies = numSpecies;
    params.numReactions = impl_->flatNet.numReactions;
    params.numObservables = numObs;
    params.numOutputPoints = numPoints;
    params.batchSize = batchSize;
    params.maxSimSteps = static_cast<uint32_t>(options.maxSimSteps);
    params.tStart = 0.0f;
    params.tEnd = durationF32;
    params.baseSeed = effectiveSeed;
    params.hasFunctional = impl_->flatNet.hasFunctional ? 1u : 0u;
    params.maxSimStepsSpecified = options.maxSimStepsSpecified ? 1u : 0u;

    const std::size_t stateBytes = checkedBufferBytes(batchSize, numSpecies * sizeof(int32_t));
    const std::size_t obsBytes = checkedBufferBytes(
        checkedBufferBytes(batchSize, numPoints), numObs * sizeof(float));
    const std::size_t speciesBytes = checkedBufferBytes(
        checkedBufferBytes(batchSize, numPoints), numSpecies * sizeof(int32_t));
    const std::size_t eventBytes = batchSize * sizeof(uint32_t);
    const std::size_t errorBytes = batchSize * sizeof(uint32_t);
    const std::size_t timesBytes = numPoints * sizeof(float);

    metrics.memoryUsageBytes = impl_->staticMemoryBytes + stateBytes + obsBytes +
        speciesBytes + eventBytes + errorBytes + timesBytes;

    // Host -> Device Transfer
    const auto tStartH2D = std::chrono::high_resolution_clock::now();

    ObjCOwned<id<MTLBuffer>> bufParams;
    ObjCOwned<id<MTLBuffer>> bufOutputTimes;
    ObjCOwned<id<MTLBuffer>> bufStates;
    ObjCOwned<id<MTLBuffer>> bufObservables;
    ObjCOwned<id<MTLBuffer>> bufEventCounts;
    ObjCOwned<id<MTLBuffer>> bufSpeciesHistory;
    ObjCOwned<id<MTLBuffer>> bufErrorFlags;

    @autoreleasepool {
        bufParams.reset([impl_->device.get() newBufferWithBytes:&params length:sizeof(GpuSimParams) options:MTLResourceStorageModeShared]);
        bufOutputTimes.reset([impl_->device.get() newBufferWithBytes:h_relOutputTimes.data() length:timesBytes options:MTLResourceStorageModeShared]);
        bufStates.reset([impl_->device.get() newBufferWithLength:(stateBytes > 0 ? stateBytes : sizeof(int32_t)) options:MTLResourceStorageModeShared]);
        bufObservables.reset([impl_->device.get() newBufferWithLength:(obsBytes > 0 ? obsBytes : sizeof(float)) options:MTLResourceStorageModeShared]);
        bufEventCounts.reset([impl_->device.get() newBufferWithLength:eventBytes options:MTLResourceStorageModeShared]);
        bufSpeciesHistory.reset([impl_->device.get() newBufferWithLength:(speciesBytes > 0 ? speciesBytes : sizeof(int32_t)) options:MTLResourceStorageModeShared]);
        bufErrorFlags.reset([impl_->device.get() newBufferWithLength:errorBytes options:MTLResourceStorageModeShared]);
    }
    if (!bufParams || !bufOutputTimes || !bufStates || !bufObservables ||
        !bufEventCounts || !bufSpeciesHistory || !bufErrorFlags) {
        throw std::runtime_error("Metal backend: failed to allocate batch buffers");
    }
    std::memset([bufErrorFlags.get() contents], 0, errorBytes);

    const auto tEndH2D = std::chrono::high_resolution_clock::now();
    metrics.hostToDeviceTransferMs =
        std::chrono::duration<double, std::milli>(tEndH2D - tStartH2D).count();

    // GPU Simulation Execution
    const auto tStartSim = std::chrono::high_resolution_clock::now();

    @autoreleasepool {
        id<MTLCommandBuffer> cmdBuf = [impl_->commandQueue.get() commandBuffer];
        if (!cmdBuf) {
            throw std::runtime_error("Metal backend: failed to create command buffer");
        }
        id<MTLComputeCommandEncoder> enc = [cmdBuf computeCommandEncoder];
        if (!enc) {
            throw std::runtime_error("Metal backend: failed to create compute encoder");
        }

        [enc setComputePipelineState:impl_->pipelineState.get()];
        [enc setBuffer:bufParams.get() offset:0 atIndex:0];
        [enc setBuffer:impl_->bufRateConstants.get() offset:0 atIndex:1];
        [enc setBuffer:impl_->bufReactantOffsets.get() offset:0 atIndex:2];
        [enc setBuffer:impl_->bufReactantSpecies.get() offset:0 atIndex:3];
        [enc setBuffer:impl_->bufReactantStoichOffsets.get() offset:0 atIndex:4];
        [enc setBuffer:impl_->bufReactChangeOffsets.get() offset:0 atIndex:5];
        [enc setBuffer:impl_->bufReactChangeSpecies.get() offset:0 atIndex:6];
        [enc setBuffer:impl_->bufProdChangeOffsets.get() offset:0 atIndex:7];
        [enc setBuffer:impl_->bufProdChangeSpecies.get() offset:0 atIndex:8];
        [enc setBuffer:impl_->bufObsOffsets.get() offset:0 atIndex:9];
        [enc setBuffer:impl_->bufObsSpecies.get() offset:0 atIndex:10];
        [enc setBuffer:impl_->bufObsWeights.get() offset:0 atIndex:11];
        [enc setBuffer:bufOutputTimes.get() offset:0 atIndex:12];
        [enc setBuffer:impl_->bufInitialSpecies.get() offset:0 atIndex:13];
        [enc setBuffer:bufStates.get() offset:0 atIndex:14];
        [enc setBuffer:bufObservables.get() offset:0 atIndex:15];
        [enc setBuffer:bufEventCounts.get() offset:0 atIndex:16];
        [enc setBuffer:bufSpeciesHistory.get() offset:0 atIndex:17];
        [enc setBuffer:impl_->bufReactionFlags.get() offset:0 atIndex:18];
        [enc setBuffer:impl_->bufRxnVmOffsets.get() offset:0 atIndex:19];
        [enc setBuffer:impl_->bufRxnVmLens.get() offset:0 atIndex:20];
        [enc setBuffer:impl_->bufVmCode.get() offset:0 atIndex:21];
        [enc setBuffer:bufErrorFlags.get() offset:0 atIndex:22];

        MTLSize gridSize = MTLSizeMake(batchSize, 1, 1);
        const NSUInteger maxThreads = impl_->pipelineState.get().maxTotalThreadsPerThreadgroup;
        const NSUInteger threadGroupSize = (maxThreads < 64) ? maxThreads : 64;
        MTLSize tgSize = MTLSizeMake(threadGroupSize, 1, 1);

        [enc dispatchThreads:gridSize threadsPerThreadgroup:tgSize];
        [enc endEncoding];

        [cmdBuf commit];
        [cmdBuf waitUntilCompleted];
        if (cmdBuf.status != MTLCommandBufferStatusCompleted) {
            const std::string detail = cmdBuf.error
                ? [[cmdBuf.error localizedDescription] UTF8String]
                : "unknown command buffer error";
            throw std::runtime_error("Metal backend: command execution failed: " + detail);
        }
        const auto* errFlags = static_cast<const uint32_t*>([bufErrorFlags.get() contents]);
        for (uint32_t b = 0; b < batchSize; ++b) {
            if (errFlags[b] == 4u) {
                throw std::runtime_error(
                    "Metal backend: runtime functional rate species/observable count exceeded "
                    "float32 exact integer range (2^24) in trajectory " +
                    std::to_string(b) + "; falling back to CPU");
            }
            if (errFlags[b] == 5u) {
                throw std::runtime_error(
                    "Metal backend: SSA time/progress stagnation or event budget exceeded in trajectory " +
                    std::to_string(b) + " (reaction rate too stiff for GPU SSA)");
            }
            if (errFlags[b] == 3u) {
                throw std::runtime_error(
                    "Metal backend: population overflowed int32 range in trajectory " +
                    std::to_string(b) + "; falling back to CPU");
            }
            if (errFlags[b] == 2u) {
                throw std::runtime_error(
                    "Metal backend: runtime propensity dynamic range exceeded float32 resolution in trajectory " +
                    std::to_string(b) + "; falling back to CPU");
            }
            if (errFlags[b] != 0u) {
                throw std::runtime_error(
                    "Metal backend: invalid/non-finite functional rate in trajectory " +
                    std::to_string(b));
            }
        }
    }

    const auto tEndSim = std::chrono::high_resolution_clock::now();
    metrics.simulationTimeMs =
        std::chrono::duration<double, std::milli>(tEndSim - tStartSim).count();

    // Device -> Host Transfer
    const auto tStartD2H = std::chrono::high_resolution_clock::now();

    metrics.trajectoryEventCounts.resize(batchSize);
    std::memcpy(metrics.trajectoryEventCounts.data(), [bufEventCounts.get() contents], eventBytes);

    if (stateBytes > 0) {
        metrics.finalSpecies.resize(static_cast<std::size_t>(batchSize) * numSpecies);
        std::memcpy(metrics.finalSpecies.data(), [bufStates.get() contents], stateBytes);
    }

    std::vector<float> allObs;
    if (obsBytes > 0) {
        allObs.resize(static_cast<std::size_t>(batchSize) * numPoints * numObs);
        std::memcpy(allObs.data(), [bufObservables.get() contents], obsBytes);
        metrics.finalObservables.resize(static_cast<std::size_t>(batchSize) * numObs, 0.0f);
        for (uint32_t b = 0; b < batchSize; ++b) {
            for (uint32_t g = 0; g < numObs; ++g) {
                metrics.finalObservables[static_cast<std::size_t>(b) * numObs + g] =
                    allObs[(static_cast<std::size_t>(b) * numPoints + (numPoints - 1)) * numObs + g];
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
        std::memcpy(allSpecies.data(), [bufSpeciesHistory.get() contents], speciesBytes);
        metrics.meanSpecies.assign(numPoints, std::vector<double>(numSpecies, 0.0));
        metrics.stdSpecies.assign(numPoints, std::vector<double>(numSpecies, 0.0));
        for (uint32_t step = 0; step < numPoints; ++step) {
            for (uint32_t s = 0; s < numSpecies; ++s) {
                RunningMoments moments;
                for (uint32_t b = 0; b < batchSize; ++b) {
                    const double value = static_cast<double>(
                        allSpecies[(static_cast<std::size_t>(b) * numPoints + step) * numSpecies + s]);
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
        const auto& obsOffsets = impl_->flatNet.obsOffsets;
        const auto& obsSpecies = impl_->flatNet.obsSpecies;
        const auto& obsWeights = impl_->flatNet.obsWeights;
        for (uint32_t step = 0; step < numPoints; ++step) {
            for (uint32_t g = 0; g < numObs; ++g) {
                RunningMoments moments;
                const uint32_t oStart = obsOffsets[g];
                const uint32_t oEnd = obsOffsets[g + 1];
                for (uint32_t b = 0; b < batchSize; ++b) {
                    double val = 0.0;
                    if (speciesBytes > 0) {
                        const std::size_t rowBase =
                            (static_cast<std::size_t>(b) * numPoints + step) * numSpecies;
                        for (uint32_t i = oStart; i < oEnd; ++i) {
                            val += static_cast<double>(obsWeights[i]) *
                                   static_cast<double>(allSpecies[rowBase + obsSpecies[i]]);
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
            metrics.finalObservables.resize(static_cast<std::size_t>(batchSize) * numObs, 0.0f);
            for (uint32_t b = 0; b < batchSize; ++b) {
                const std::size_t spBase = static_cast<std::size_t>(b) * numSpecies;
                for (uint32_t g = 0; g < numObs; ++g) {
                    double val = 0.0;
                    for (uint32_t i = obsOffsets[g]; i < obsOffsets[g + 1]; ++i) {
                        val += static_cast<double>(obsWeights[i]) *
                               static_cast<double>(metrics.finalSpecies[spBase + obsSpecies[i]]);
                    }
                    metrics.finalObservables[static_cast<std::size_t>(b) * numObs + g] =
                        static_cast<float>(val);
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

GpuBackendProbe probeMetalBackend() {
    GpuBackendProbe probe;
    @autoreleasepool {
        ObjCOwned<id<MTLDevice>> dev(MTLCreateSystemDefaultDevice());
        if (!dev) {
            probe.failure = "no Metal device available on this system";
        } else {
            probe.device = [[dev.get() name] UTF8String];
        }
    }
    return probe;
}

std::unique_ptr<GpuSsaBackend> makeMetalSsaBackend(const FlattenedReactionNetwork& net) {
    return std::make_unique<MetalSsaBackend>(net);
}

} // namespace bng::engine

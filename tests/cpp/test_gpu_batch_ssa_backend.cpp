// Contract test for the batched-SSA GPU backend registry.
//
// The registry is what decides whether a batch runs on an accelerator or on the
// CPU pool, so its selection, naming, and fail-closed behaviour are
// user-visible: a typo in a backend name must never silently degrade to the CPU
// pool, and a build without any backend must say so instead of pretending.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "compile/CompiledModel.hpp"
#include "engine/BatchSsa.hpp"
#include "engine/gpu/GpuSsaBackend.hpp"
#include "engine/gpu/NfnextGpuBackend.hpp"
#include "nfnext/from_bng.hpp"
#include "parser/ParseBngl.hpp"

using namespace bng::engine;

namespace {

FlattenedReactionNetwork emptyNetwork() {
    return FlattenedReactionNetwork{};
}

} // anonymous namespace

TEST_CASE("every known GPU backend is reported with a stable name", "[gpu]") {
    const auto inventory = gpuBackendInventory();

    std::vector<std::string> names;
    for (const auto& status : inventory) {
        names.push_back(status.name);
        // A backend that was not compiled in must say so rather than claim a device.
        if (!status.compiled) {
            CHECK_FALSE(status.available);
            CHECK(status.detail == "not compiled into this build");
        }
        if (status.available) {
            CHECK(status.compiled);
            CHECK_FALSE(status.detail.empty());
        }
    }
    // Order is stable so "the first available backend" is deterministic.
    REQUIRE(names == std::vector<std::string>{"cuda", "metal"});
}

TEST_CASE("the default backend is one that is actually available", "[gpu]") {
    const auto selected = defaultGpuBackend();
    const auto inventory = gpuBackendInventory();

    if (selected == GpuBackendKind::None) {
        CHECK(std::none_of(inventory.begin(), inventory.end(),
                           [](const GpuBackendStatus& s) { return s.available; }));
    } else {
        REQUIRE(gpuBackendAvailable(selected));
    }
    // Nothing may be reported available that the default selection skipped over
    // without an error; the name must match an inventory entry.
    const std::string name = gpuBackendName(selected);
    CHECK((name == "none" || name == "cuda" || name == "metal"));
}

TEST_CASE("backend names round-trip and unknown names fail closed", "[gpu]") {
    CHECK(gpuBackendFromName("") == GpuBackendKind::Auto);
    CHECK(gpuBackendFromName("auto") == GpuBackendKind::Auto);
    CHECK(gpuBackendFromName("CUDA") == GpuBackendKind::Cuda);
    CHECK(gpuBackendFromName("Metal") == GpuBackendKind::Metal);
    CHECK(gpuBackendFromName("none") == GpuBackendKind::None);
    CHECK(gpuBackendFromName("cpu") == GpuBackendKind::None);

    // A typo must be an error, not a silent CPU fallback.
    CHECK_THROWS_AS(gpuBackendFromName("opencl"), std::runtime_error);
    CHECK_THROWS_AS(gpuBackendFromName("vulkan"), std::runtime_error);

    for (const auto kind : {GpuBackendKind::Cuda, GpuBackendKind::Metal, GpuBackendKind::None}) {
        CHECK(gpuBackendFromName(gpuBackendName(kind)) == kind);
    }
}

TEST_CASE("a backend-provided full species grid is not collapsed", "[gpu]") {
    // The finite-GPU kernels now emit a [time][species] grid. The shared
    // converter must preserve it; only a final-state-only backend may be
    // reduced to a single time point.
    BatchSsaMetrics metrics;
    metrics.batchSize = 2;
    metrics.timePoints = {0.0f, 1.0f, 2.0f};
    metrics.finalSpecies = {3, 4};
    metrics.meanSpecies = {{1.0, 2.0}, {3.0, 4.0}, {5.0, 6.0}};
    metrics.stdSpecies = {{0.5, 0.5}, {0.5, 0.5}, {0.5, 0.5}};

    detail::fillDoubleFields(metrics);

    REQUIRE(metrics.timePointsDouble.size() == 3);
    REQUIRE(metrics.meanSpecies.size() == 3);
    REQUIRE(metrics.stdSpecies.size() == 3);
    CHECK(metrics.meanSpecies[2][1] == 6.0);
    CHECK(metrics.stdSpecies[0][0] == 0.5);
}

TEST_CASE("selecting 'none' yields no backend instead of an error", "[gpu]") {
    CHECK(makeGpuSsaBackend(GpuBackendKind::None, emptyNetwork()) == nullptr);
}

TEST_CASE("selecting an unavailable backend raises rather than approximating", "[gpu]") {
    for (const auto& status : gpuBackendInventory()) {
        if (status.available) {
            continue;
        }
        if (status.compiled) {
            // Compiled in but no device: constructing must fail loudly.
            CHECK_THROWS_AS(makeGpuSsaBackend(status.kind, emptyNetwork()),
                            std::runtime_error);
        } else {
            // Not compiled in: the message must name the configure switch.
            CHECK_THROWS_WITH(
                makeGpuSsaBackend(status.kind, emptyNetwork()),
                Catch::Matchers::ContainsSubstring("not compiled into this build"));
        }
    }
}

TEST_CASE("accelerators are only attempted above the launch-overhead threshold", "[gpu]") {
    // Documented in docs/GPU_BATCH_SSA_EVALUATION.md: below these sizes the CPU
    // pool wins, so a small batch must not pay for a device round trip.
    CHECK_FALSE(gpuBatchSsaWorthwhile(kGpuBatchMinReactions, kGpuBatchMinTrajectories - 1));
    CHECK_FALSE(gpuBatchSsaWorthwhile(kGpuBatchMinReactions - 1, kGpuBatchMinTrajectories));
    CHECK(gpuBatchSsaWorthwhile(kGpuBatchMinReactions, kGpuBatchMinTrajectories));
}

TEST_CASE("NFnext Metal unary min-heap, pipeline cache, and direct-obs graph fast paths match CPU",
          "[gpu][nfnext]") {
    bool metalAvailable = false;
    for (const auto& entry : gpuBackendInventory()) {
        if (entry.name == "metal" && entry.available) {
            metalAvailable = true;
            break;
        }
    }
    if (!metalAvailable) {
        SUCCEED("Metal backend not available on this host");
        return;
    }

    // 1. Unary-state min-heap deterministic replay across repeated calls (cached pipeline) + CPU parity.
    {
        const auto ast = bng::parser::parseModel(R"BNGL(
begin parameters
  k01 1.2
  k10 0.8
  k12 1.5
  k20 0.9
end parameters
begin molecule types
  R(s~0~1~2)
end molecule types
begin seed species
  R(s~0) 150
end seed species
begin observables
  Molecules R0 R(s~0)
  Molecules R1 R(s~1)
  Molecules R2 R(s~2)
end observables
begin reaction rules
  R(s~0) -> R(s~1) k01
  R(s~1) -> R(s~0) k10
  R(s~1) -> R(s~2) k12
  R(s~2) -> R(s~0) k20
end reaction rules
)BNGL");
        REQUIRE(ast);
        const bng::compile::CompiledModel model(*ast);
        REQUIRE(model.valid());

        NfnextGpuRequest req;
        req.sampleTimes = {0.0, 2.0};
        req.batchSize = 128;
        req.seed = 4242;
        req.backend = "metal";
        req.mode = "unary";

        const auto r1 = simulateNfnextGpu(model, req);
        const auto r2 = simulateNfnextGpu(model, req);
        REQUIRE(r1.eventCounts == r2.eventCounts);
        REQUIRE(r1.observables == r2.observables);

        double cpuMeanR2 = 0.0;
        constexpr int kCpuRuns = 40;
        for (int i = 0; i < kCpuRuns; ++i) {
            nfnext::BngExecutionRequest creq;
            creq.sample_times = {0.0, 2.0};
            creq.seed = static_cast<std::uint64_t>(4300 + i);
            const auto cres = nfnext::executeFromBioNetGen(model, creq);
            cpuMeanR2 += cres.rows.back().at(3);
        }
        cpuMeanR2 /= static_cast<double>(kCpuRuns);

        double gpuMeanR2 = 0.0;
        const std::size_t nObs = r1.observableNames.size();
        for (std::size_t t = 0; t < r1.batchSize; ++t) {
            gpuMeanR2 += r1.observables[(t * 2u + 1u) * nObs + 2u];
        }
        gpuMeanR2 /= static_cast<double>(r1.batchSize);
        CHECK(std::abs(gpuMeanR2 - cpuMeanR2) <= 5.0);
    }

    // 2. Graph kernel: O(1) Create + direct match-list dynamic observable (logistic growth).
    {
        const auto ast = bng::parser::parseModel(R"BNGL(
begin parameters
  K 400
  r 0.6
end parameters
begin molecule types
  E()
end molecule types
begin seed species
  E() 80
end seed species
begin observables
  Molecules Etot E()
end observables
begin reaction rules
  E() -> E() + E() r*(K-Etot())/K
end reaction rules
)BNGL");
        REQUIRE(ast);
        const bng::compile::CompiledModel model(*ast);
        REQUIRE(model.valid());

        NfnextGpuRequest req;
        req.sampleTimes = {0.0, 3.0};
        req.batchSize = 128;
        req.seed = 5151;
        req.backend = "metal";
        req.mode = "graph";

        const auto g1 = simulateNfnextGpu(model, req);
        const auto g2 = simulateNfnextGpu(model, req);
        REQUIRE(g1.eventCounts == g2.eventCounts);
        REQUIRE(g1.observables == g2.observables);

        double cpuMeanE = 0.0;
        constexpr int kCpuRuns = 40;
        for (int i = 0; i < kCpuRuns; ++i) {
            nfnext::BngExecutionRequest creq;
            creq.sample_times = {0.0, 3.0};
            creq.seed = static_cast<std::uint64_t>(5200 + i);
            const auto cres = nfnext::executeFromBioNetGen(model, creq);
            cpuMeanE += cres.rows.back().at(1);
        }
        cpuMeanE /= static_cast<double>(kCpuRuns);

        double gpuMeanE = 0.0;
        for (std::size_t t = 0; t < g1.batchSize; ++t) {
            gpuMeanE += g1.observables[t * 2u + 1u];
        }
        gpuMeanE /= static_cast<double>(g1.batchSize);
        CHECK(std::abs(gpuMeanE - cpuMeanE) <= 10.0);
    }
}

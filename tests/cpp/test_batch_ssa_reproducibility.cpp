// Reproducibility of the multi-worker CPU batch-SSA pool.
//
// The pool shares one OdeIntegrator across its worker threads.  The observable
// scratch that a state-dependent rate law resolves against therefore has to be
// per-worker: when it was a member of the shared integrator, one worker's
// rate expression could read another worker's trajectory state, and the
// ensemble produced for a fixed seed differed between runs of the same binary.
//
// The regression this file guards is a data race, so it is asserted the way a
// race shows up: two runs of the same binary with the same seed must produce
// the same ensemble, and the pool must agree with the single-worker pool,
// whose result is free of any cross-worker interference.

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "ast/Expression.hpp"
#include "compile/CompiledRateLaw.hpp"
#include "engine/BatchSsa.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "nfnext/include/nfnext/function_vm.hpp"
#include "parser/BNGAstVisitor.hpp"

using namespace bng;

namespace {

// The two models live under tests/fixtures/batch_ssa/ so that the benchmark
// driver (benchmarks/batch_ssa/bench_batch_ssa.cpp) can reproduce the same
// measurement outside the test binary.
std::string fixturePath(const std::string& name) {
    return std::string(BNG3_SOURCE_DIR) + "/tests/fixtures/batch_ssa/" + name;
}

// A model whose second reaction's rate law reads an observable, i.e. a
// state-dependent rate law.  The observable is the value the shared scratch
// used to carry between the workers of the batch pool.
std::unique_ptr<ast::Model> parseStateDependentRateModel() {
    return parser::parseModelFromFile(
        fixturePath("functional_rate_observable.bngl"));
}

// The same network without a state-dependent rate law: every rate is a
// constant, so the observable scratch is never touched.
std::unique_ptr<ast::Model> parseConstantRateModel() {
    return parser::parseModelFromFile(fixturePath("constant_rate.bngl"));
}

engine::BatchSsaOptions poolOptions(std::size_t batchSize) {
    engine::BatchSsaOptions options;
    options.tStart = 0.0;
    options.tEnd = 5.0;
    options.nSteps = 10;
    options.baseSeed = 42;
    options.batchSize = batchSize;
    return options;
}

// Every number the pool reports, compared exactly.  A reproducibility check
// that tolerates a rounding difference would not detect a race: the race
// changes which trajectory a rate law sees, not how a number is rounded.
void requireSameEnsemble(const engine::BatchSsaMetrics& left,
                         const engine::BatchSsaMetrics& right) {
    REQUIRE(left.batchSize == right.batchSize);
    REQUIRE(left.totalEvents == right.totalEvents);
    REQUIRE(left.observableNames == right.observableNames);
    REQUIRE(left.timePoints == right.timePoints);
    REQUIRE(left.trajectoryEventCounts == right.trajectoryEventCounts);
    REQUIRE(left.finalSpecies == right.finalSpecies);
    REQUIRE(left.finalObservables == right.finalObservables);
    REQUIRE(left.observableMeans == right.observableMeans);
    REQUIRE(left.observableStdDevs == right.observableStdDevs);
    REQUIRE(left.meanObservables == right.meanObservables);
    REQUIRE(left.stdObservables == right.stdObservables);
}

} // namespace

TEST_CASE("the multi-worker batch SSA pool is reproducible for a state-dependent rate law",
          "[BatchSsa][Reproducibility]") {
    auto model = parseStateDependentRateModel();
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();

    // The model must actually exercise the state-dependent path, otherwise
    // the assertions below would hold for the wrong reason.
    REQUIRE(engine::OdeIntegrator(*model, network).hasFunctionalRates());

    engine::CpuBatchSsaSimulator simulator(*model, network);
    const auto options = poolOptions(400);

    const auto first = simulator.simulateMultiCore(options, 4);
    const auto second = simulator.simulateMultiCore(options, 4);

    // The same binary, the same seed, the same batch: the same ensemble.
    requireSameEnsemble(first, second);
    REQUIRE(first.totalEvents > 0);
}

TEST_CASE("the multi-worker batch SSA pool agrees with the single-worker pool "
          "for a state-dependent rate law",
          "[BatchSsa][Reproducibility]") {
    auto model = parseStateDependentRateModel();
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();

    engine::CpuBatchSsaSimulator simulator(*model, network);
    const auto options = poolOptions(400);

    const auto multi = simulator.simulateMultiCore(options, 4);
    const auto single = simulator.simulateSingleWorker(options);

    // Every trajectory is seeded from (baseSeed, trajectory index), so the
    // worker that runs it must not change it.  A rate law that resolved
    // against a shared observable scratch would break this: the trajectory
    // would follow another worker's state.
    REQUIRE(single.trajectoryEventCounts == multi.trajectoryEventCounts);
    REQUIRE(single.finalSpecies == multi.finalSpecies);
    REQUIRE(single.finalObservables == multi.finalObservables);
}

TEST_CASE("the multi-worker batch SSA pool is reproducible for a constant rate model",
          "[BatchSsa][Reproducibility]") {
    auto model = parseConstantRateModel();
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();

    REQUIRE_FALSE(engine::OdeIntegrator(*model, network).hasFunctionalRates());

    engine::CpuBatchSsaSimulator simulator(*model, network);
    const auto options = poolOptions(400);

    const auto first = simulator.simulateMultiCore(options, 4);
    const auto second = simulator.simulateMultiCore(options, 4);

    requireSameEnsemble(first, second);
    REQUIRE(first.totalEvents > 0);
}

TEST_CASE("BatchSsa preserves endpoint alignment and normalizes 4-arg MM against float32 overflow",
          "[BatchSsa][MM]") {
    auto model = parser::parseModel(R"(
begin model
begin parameters
  kcat 1152921504606846976.0
  Km 73786976294838206464.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 100
  E() 50
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();

    // Verify FlattenedReactionNetwork compiles 4-arg MM with large Km (2^66, whose square overflows float32) without failing.
    const auto flat = engine::FlattenedReactionNetwork::fromModelAndNetwork(*model, network);
    REQUIRE(flat.numReactions == 1);
    CHECK_FALSE(flat.vmCode.empty());

    engine::CpuBatchSsaSimulator simulator(*model, network);
    engine::BatchSsaOptions opts;
    opts.tStart = 0.0;
    opts.tEnd = 0.7;
    opts.nSteps = 7;
    opts.batchSize = 64;
    opts.baseSeed = 42;
    const auto metrics = simulator.simulateMultiCore(opts, 2);
    REQUIRE(metrics.timePointsDouble.size() == 8);
    CHECK(metrics.timePointsDouble.back() == opts.tEnd);
    // kcat * St * Et / Km = 2^60 * 100 * 50 / 2^66 = 78.125/s initially.
    CHECK(metrics.meanObservables.back()[2] > 30.0);
}

TEST_CASE("CompiledRateLaw matches ast::Expression on factorial, sign, min/max, delay, Sat/MM/Hill arity, and rate-string division",
          "[CompiledRateLaw][Audit]") {
    compile::SymbolTable symbols;
    compile::RateEvaluationContext ctx;
    const double nanVal = std::numeric_limits<double>::quiet_NaN();

    // 1. factorial rejects non-integer, negative, and > 170 just like Expression::evaluate
    {
        auto fFrac = compile::CompiledRateLaw::compile(
            ast::Expression::function("factorial", {ast::Expression::number(3.5)}), symbols);
        CHECK_THROWS_AS(fFrac.evaluate(ctx), std::domain_error);

        auto fNeg = compile::CompiledRateLaw::compile(
            ast::Expression::function("factorial", {ast::Expression::number(-1.0)}), symbols);
        CHECK_THROWS_AS(fNeg.evaluate(ctx), std::domain_error);

        auto fOver = compile::CompiledRateLaw::compile(
            ast::Expression::function("factorial", {ast::Expression::number(171.0)}), symbols);
        CHECK_THROWS_AS(fOver.evaluate(ctx), std::overflow_error);

        auto fOk = compile::CompiledRateLaw::compile(
            ast::Expression::function("factorial", {ast::Expression::number(5.0)}), symbols);
        CHECK(fOk.evaluate(ctx) == 120.0);
    }

    // 2. sign(NaN), min(1, NaN), max(1, NaN) propagate NaN; empty min/max throw
    {
        auto fSignNan = compile::CompiledRateLaw::compile(
            ast::Expression::function("sign", {ast::Expression::number(nanVal)}), symbols);
        CHECK(std::isnan(fSignNan.evaluate(ctx)));

        auto fMinNan = compile::CompiledRateLaw::compile(
            ast::Expression::function("min", {ast::Expression::number(1.0), ast::Expression::number(nanVal)}),
            symbols);
        CHECK(std::isnan(fMinNan.evaluate(ctx)));

        auto fMaxNan = compile::CompiledRateLaw::compile(
            ast::Expression::function("max", {ast::Expression::number(1.0), ast::Expression::number(nanVal)}),
            symbols);
        CHECK(std::isnan(fMaxNan.evaluate(ctx)));

        auto fMinEmpty = compile::CompiledRateLaw::compile(
            ast::Expression::function("min", {}), symbols);
        CHECK_THROWS_AS(fMinEmpty.evaluate(ctx), std::runtime_error);
    }

    // 3. delay validates duration and requires historical-state resolver for tau > 0
    {
        auto fNegDelay = compile::CompiledRateLaw::compile(
            ast::Expression::function("delay", {ast::Expression::number(4.0), ast::Expression::number(-1.0)}),
            symbols);
        CHECK_THROWS_AS(fNegDelay.evaluate(ctx), std::runtime_error);

        auto fPosDelay = compile::CompiledRateLaw::compile(
            ast::Expression::function("delay", {ast::Expression::number(4.0), ast::Expression::number(1.0)}),
            symbols);
        CHECK_THROWS_AS(fPosDelay.evaluate(ctx), std::runtime_error);

        auto fZeroDelay = compile::CompiledRateLaw::compile(
            ast::Expression::function("delay", {ast::Expression::number(4.0), ast::Expression::number(0.0)}),
            symbols);
        CHECK(fZeroDelay.evaluate(ctx) == 4.0);
    }

    // 4. Sat/MM/Hill enforce exact arity matching Expression::evaluate
    {
        auto fSat2 = compile::CompiledRateLaw::compile(
            ast::Expression::function("Sat", {ast::Expression::number(2.0), ast::Expression::number(3.0)}),
            symbols);
        CHECK_THROWS_AS(fSat2.evaluate(ctx), std::runtime_error);

        auto fMM2 = compile::CompiledRateLaw::compile(
            ast::Expression::function("MM", {ast::Expression::number(2.0), ast::Expression::number(3.0)}),
            symbols);
        CHECK_THROWS_AS(fMM2.evaluate(ctx), std::runtime_error);

        auto fHill3 = compile::CompiledRateLaw::compile(
            ast::Expression::function("Hill", {ast::Expression::number(2.0), ast::Expression::number(3.0),
                                               ast::Expression::number(1.0)}),
            symbols);
        CHECK_THROWS_AS(fHill3.evaluate(ctx), std::runtime_error);
    }

    // 5. evaluateRateString preserves IEEE division by zero instead of returning 0.0
    {
        const double infVal = compile::evaluateRateString("1/0", [](const std::string&) { return 0.0; });
        CHECK(std::isinf(infVal));
    }
}

TEST_CASE("BatchSsa ReactantCountRef matches OdeIntegrator raw species count on homodimer rules",
          "[BatchSsa][Audit]") {
    auto model = parser::parseModel(R"(
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 2
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() + A() -> B() k * reactant_2
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();

    const auto flat = engine::FlattenedReactionNetwork::fromModelAndNetwork(*model, network);
    REQUIRE(flat.numReactions == 1);
    bool foundSpeciesCountOp = false;
    for (const auto& ins : flat.vmCode) {
        if (ins.op == engine::kBatchVmSpeciesCount) {
            foundSpeciesCountOp = true;
            // reactant_2 must load raw population (offset 0.0f), not (population - 1).
            CHECK(ins.value == 0.0f);
        }
    }
    CHECK(foundSpeciesCountOp);
}

TEST_CASE("nfnext FunctionVM treats NaN as falsy in if() and propagates NaN in min/max",
          "[nfnext][Audit]") {
    nfnext::FunctionEnvironment env;
    env.addParameter("x", std::numeric_limits<double>::quiet_NaN(), 0);
    nfnext::FunctionCompilerOptions opts;
    opts.nonfinite_policy = nfnext::NonFinitePolicy::Allow;
    nfnext::FunctionCompiler compiler(opts);

    auto fnIf = compiler.compile("if(x, 10, 20)", env);
    CHECK(fnIf.evaluate(env) == 20.0);

    auto fnMin = compiler.compile("min(5, x)", env);
    CHECK(std::isnan(fnMin.evaluate(env)));

    auto fnMax = compiler.compile("max(5, x)", env);
    CHECK(std::isnan(fnMax.evaluate(env)));
}

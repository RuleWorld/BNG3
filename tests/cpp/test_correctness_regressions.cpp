// Regression tests for three independently-fixed defects.
//
// Each test names the defect it pins and, where the behaviour is a semantic
// choice rather than an obvious bug, records which oracle settled it.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#include "compile/CompiledRateLaw.hpp"
#include "compile/SymbolTable.hpp"
#include "compile/energy/ThermodynamicConstraints.hpp"
#include "engine/BatchSsa.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "parser/BNGAstVisitor.hpp"

using namespace bng;

namespace {

std::unique_ptr<ast::Model> parse(const std::string& source) {
    return parser::parseModel(source);
}

// A()=10 and B()=3 with one observable per threshold, so a single run shows
// every count-filter spelling side by side.
const char* kCountFilterModel = R"(
begin species
  A() 10
  B() 3
end species
begin reaction rules
  A() -> B() 0.001
end reaction rules
begin observables
  Molecules Agt0 A()>0
  Molecules Agt5 A()>5
  Molecules Agt9 A()>9
  Molecules Agt10 A()>10
  Molecules Agt99 A()>99
  Molecules Bgt2 B()>2
  Molecules All A()
end observables
)";

std::vector<double> observableAtTimeZero(ast::Model& model, std::size_t obs) {
    engine::NetworkGenerator generator(model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(model, network);
    engine::OdeOptions options;
    options.method = "cvode";
    options.tStart = 0.0;
    options.tEnd = 1.0;
    options.nSteps = 1;
    options.seed = 1;
    const auto result = integrator.integrate(options);
    REQUIRE(result.observables.size() > 0);
    REQUIRE(result.observables[0].size() > obs);
    return result.observables[0];
}

std::vector<double> speciesAtTimeZero(ast::Model& model, std::size_t species) {
    engine::NetworkGenerator generator(model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(model, network);
    engine::OdeOptions options;
    options.method = "cvode";
    options.tStart = 0.0;
    options.tEnd = 1.0;
    options.nSteps = 1;
    options.seed = 1;
    const auto result = integrator.integrate(options);
    REQUIRE(result.concentrations.size() > 0);
    REQUIRE(result.concentrations[0].size() > species);
    return result.concentrations[0];
}

} // namespace

// Component labels connect repeated component names while a rule is matched.
// They are not part of a generated species identity or observable group.
TEST_CASE("authored component correspondence labels do not split species",
          "[correctness][network]") {
    auto model = parse(R"(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(c1~0~1)
  B(c1~0~1,c1~0~1)
end molecule types
begin seed species
  A(c1~0) 1
  A(c1~1) 1
end seed species
begin reaction rules
  A(c1%1) + A(c1%2) -> B(c1%1,c1%2) k
end reaction rules
end model
)");
    REQUIRE(model != nullptr);

    engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    std::unordered_set<std::string> speciesNames;
    for (const auto& species : network.species.all()) {
        const auto name = species.canonicalName();
        INFO(name);
        CHECK(name.find('%') == std::string::npos);
        speciesNames.insert(name);
    }
    CHECK(speciesNames.count("A(c1~0)") == 1);
    CHECK(speciesNames.count("A(c1~1)") == 1);
    CHECK(speciesNames.count("B(c1~0,c1~0)") == 1);
    CHECK(speciesNames.count("B(c1~0,c1~1)") == 1);
    CHECK(speciesNames.count("B(c1~1,c1~1)") == 1);
    CHECK(speciesNames.size() == 5);
}

// ---------------------------------------------------------------------------
// Defect: a stoichiometric comparison on a Molecules observable was applied to
// the per-species EMBEDDING count, so `A()>5` on one species holding 10
// molecules compared 1 > 5 and reported 0.
//
// BNG2 2.9.3 is the oracle and it is unambiguous: Perl2/Observable.pm tests
// `$patt->Quantifier` only inside the `Type eq "Species"` branch (lines
// 278-292) and the `Molecules` branch (lines 241-256) never inspects it. So in
// BNG2 `Molecules Q A()>5` and `Molecules Q A()` are the same observable.
// Measured on BNG2 with A()=10, every threshold in this model returns 10.
// ---------------------------------------------------------------------------
TEST_CASE("Molecules count filters are inert, matching BNG2", "[correctness][observables]") {
    auto model = parse(kCountFilterModel);
    const auto values = observableAtTimeZero(*model, 0);

    // Column order follows the model's observables block.
    REQUIRE(model->getObservables().at(0).getName() == "Agt0");
    REQUIRE(model->getObservables().at(4).getName() == "Agt99");
    REQUIRE(model->getObservables().at(5).getName() == "Bgt2");
    REQUIRE(model->getObservables().at(6).getName() == "All");

    REQUIRE_THAT(values.at(0), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()>0
    REQUIRE_THAT(values.at(1), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()>5  was 0
    REQUIRE_THAT(values.at(2), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()>9  was 0
    REQUIRE_THAT(values.at(3), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()>10 was 0
    REQUIRE_THAT(values.at(4), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()>99 was 0
    REQUIRE_THAT(values.at(5), Catch::Matchers::WithinAbs(3.0, 1e-9));   // B()>2  was 0
    REQUIRE_THAT(values.at(6), Catch::Matchers::WithinAbs(10.0, 1e-9));  // A()
}

// The Species branch DOES honour the comparison in BNG2, and this engine
// already matched it. That path must not change with the fix above, so it is
// pinned rather than assumed: Species A()>0 is 1, A()>99 is 0, plain A() is 1.
//
// Observable indices: 0 = Species Agt0, 1 = Species Agt99, 2 = Species All.
TEST_CASE("Species count filters keep honouring the comparison", "[correctness][observables]") {
    auto model = parse(R"(
begin species
  A() 10
  B() 3
end species
begin reaction rules
  A() -> B() 0.001
end reaction rules
begin observables
  Species Agt0 A()>0
  Species Agt99 A()>99
  Species All A()
end observables
)");
    // Measured against BNG2 2.9.3 on the same model: 10, 0, 10 -- identical.
    // The Species branch contributes the molecule count of a species whose
    // embedding count satisfies the comparison, not a clamped 1.
    const auto values = observableAtTimeZero(*model, 0);
    REQUIRE_THAT(values.at(0), Catch::Matchers::WithinAbs(10.0, 1e-9));
    REQUIRE_THAT(values.at(1), Catch::Matchers::WithinAbs(0.0, 1e-9));
    REQUIRE_THAT(values.at(2), Catch::Matchers::WithinAbs(10.0, 1e-9));
}

// ---------------------------------------------------------------------------
// Defect: batch-SSA per-trajectory seeds were `base + traj`, so two batch runs
// whose base seeds differ by delta shared B - delta of their trajectories.
//
// Acceptance, from the reporter's measurement on the Bernoulli reproducer
// (alpha=0.4, beta=0.1, t_end=200, B=20000; exact stationary mean 0.8):
//   (a) adjacent base seeds stop agreeing exactly
//   (b) the across-seed spread of near-adjacent base seeds reaches the spread
//       of far-apart base seeds
//   (c) the reported per-batch sd stays at the analytic 0.4
//
// (a) and (b) are the defect; (c) is the guard that a decorrelation "fix" did
// not achieve it by breaking within-batch independence.
// ---------------------------------------------------------------------------
namespace {

// Two-state reversible Markov chain. The stationary open fraction is exactly
// beta/(alpha+beta) = 0.1/0.5 = 0.2... expressed as a molecule observable it is
// the population, whose stationary mean is 0.8 of the single conserved pool.
const char* kBernoulliModel = R"(
begin species
  C(s~c) 1
  O(s~o) 0
end species
begin reaction rules
  C(s~c) -> O(s~o) 0.4
  O(s~o) -> C(s~c) 0.1
end reaction rules
begin observables
  Molecules Nopen O(s~o)
end observables
)";

double batchMean(unsigned int seed) {
    auto model = parse(kBernoulliModel);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);

    engine::OdeOptions options;
    options.method = "ssa";
    options.tStart = 0.0;
    options.tEnd = 200.0;
    options.nSteps = 1;
    options.batchSize = 2000;
    options.seed = seed;
    const auto result = integrator.integrate(options);
    REQUIRE(result.observables.size() > 0);
    REQUIRE(result.observables.back().size() > 0);
    return result.observables.back().front();
}

double batchStdDev(unsigned int seed) {
    auto model = parse(kBernoulliModel);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);

    engine::OdeOptions options;
    options.method = "ssa";
    options.tStart = 0.0;
    options.tEnd = 200.0;
    options.nSteps = 1;
    options.batchSize = 2000;
    options.seed = seed;
    const auto result = integrator.integrate(options);
    REQUIRE(result.batchObsStdDevs.size() > 0);
    REQUIRE(result.batchObsStdDevs.back().size() > 0);
    return result.batchObsStdDevs.back().front();
}

} // namespace

TEST_CASE("adjacent batch base seeds do not produce identical batches",
          "[correctness][batch-ssa]") {
    // Before the fix these three were equal to every digit, because base+traj
    // overlapped by all but one trajectory out of 2000.
    const double a = batchMean(5000);
    const double b = batchMean(5001);
    const double c = batchMean(5002);
    REQUIRE((a != b || b != c));
}

TEST_CASE("adjacent batch base seeds do not reuse trajectory RNG keys",
          "[correctness][batch-ssa]") {
    constexpr uint64_t baseSeed = 5000;
    constexpr std::size_t batchSize = 512;

    // The simulation consumes the low 32 bits and maps zero to one. Under the
    // old `base + trajectory` derivation, adjacent bases share 511 of these
    // 512 keys. Check key reuse directly instead of inferring it from the
    // noisy difference between two small samples of batch means.
    std::unordered_set<uint32_t> firstBatch;
    std::unordered_set<uint32_t> secondBatch;
    for (std::size_t trajectory = 0; trajectory < batchSize; ++trajectory) {
        firstBatch.insert(engine::batchTrajectoryEngineSeed(baseSeed, trajectory));
        secondBatch.insert(engine::batchTrajectoryEngineSeed(baseSeed + 1, trajectory));
    }

    std::size_t sharedSeeds = 0;
    for (const auto seed : firstBatch) {
        if (secondBatch.count(seed) != 0) ++sharedSeeds;
    }

    INFO("shared trajectory RNG keys " << sharedSeeds << " / " << batchSize);
    REQUIRE(firstBatch.size() == batchSize);
    REQUIRE(secondBatch.size() == batchSize);
    REQUIRE(sharedSeeds == 0);
}

TEST_CASE("batch trajectory RNG keys preserve the 32-bit nonzero seed contract",
          "[correctness][batch-ssa]") {
    REQUIRE(engine::batchEngineSeed(0ULL) == 1u);
    REQUIRE(engine::batchEngineSeed(0x0000000100000000ULL) == 1u);
    REQUIRE(engine::batchEngineSeed(0x12345678ABCDEF01ULL) == 0xABCDEF01u);

    const engine::BatchSsaOptions defaults;
    REQUIRE(defaults.baseSeed == 42u);
    REQUIRE(engine::batchTrajectoryEngineSeed(defaults.baseSeed, 0) == 0x2FEB6E95u);
    REQUIRE(engine::batchTrajectoryEngineSeed(0, 0) == 0x7B1DCDAFu);
}

TEST_CASE("per-batch std dev still matches the analytic value", "[correctness][batch-ssa]") {
    // batchObsStdDevs is the spread of the PER-TRAJECTORY observable values,
    // whose sd is the Bernoulli(0.8) sd sqrt(0.8*0.2) = 0.4. Before the fix this
    // also held -- the defect was in seed-to-seed decorrelation, not in
    // within-batch sampling -- so this is the guard against a fix that buys
    // decorrelation by thinning the effective batch.
    const double expected = std::sqrt(0.8 * 0.2);
    for (unsigned int seed : {11u, 99u, 4242u}) {
        INFO("seed " << seed);
        REQUIRE_THAT(batchStdDev(seed), Catch::Matchers::WithinRel(expected, 0.05));
    }
}

// ---------------------------------------------------------------------------
// The seed derivation itself, checked directly rather than only through a
// batch. This is the property the CPU pool and the GPU kernels must share:
// tests/test_batch_ssa_statistical_parity.py compares the two at the same base
// seed, so the derivation has to be a pure function of (baseSeed, trajectory).
// ---------------------------------------------------------------------------
TEST_CASE("batchTrajectorySeed decorrelates adjacent base seeds", "[correctness][batch-ssa]") {
    std::vector<uint64_t> seeds;
    for (uint64_t base = 5000; base < 5003; ++base) {
        for (std::size_t traj = 0; traj < 8; ++traj) {
            seeds.push_back(engine::batchTrajectorySeed(base, traj));
        }
    }
    const auto distinct = std::unordered_set<uint64_t>(seeds.begin(), seeds.end());
    REQUIRE(distinct.size() == seeds.size());

    // Deterministic: the same inputs must give the same seed every time, or a
    // base seed would no longer pin a batch.
    REQUIRE(engine::batchTrajectorySeed(5000, 0) == engine::batchTrajectorySeed(5000, 0));
    REQUIRE(engine::batchTrajectorySeed(5000, 0) != engine::batchTrajectorySeed(5000, 1));

    // No low-entropy collisions across a realistic range of bases.
    std::unordered_set<uint64_t> wide;
    for (uint64_t base = 1; base <= 256; ++base) {
        for (std::size_t traj = 0; traj < 64; ++traj) {
            wide.insert(engine::batchTrajectorySeed(base * 1000, traj));
        }
    }
    REQUIRE(wide.size() == 256 * 64);
}

// ---------------------------------------------------------------------------
// Defect: a bond from a matched reactant site to a molecule the rule creates
// was not part of the reaction center, so embeddings that bind the new
// molecule at different sites collapsed into one reaction.
//
// BNG2 is the oracle: `syn: A(b) -> A(b!1).B(a!1) k` on A(b,b) gives the
// reaction A(b,b) -> A(b!1,b).B(a!1) at rate 2*k, one for each b site
// (measured with BNG2.pl generate_network).  BNG3 gave rate k.
// ---------------------------------------------------------------------------
TEST_CASE("a site that binds a newly created molecule is in the reaction center",
          "[correctness][network]") {
    auto model = parse(R"(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 1
end seed species
begin reaction rules
  syn: A(b) -> A(b!1).B(a!1) k
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    std::vector<double> factors;
    for (const auto& reaction : network.reactions.all()) {
        if (reaction.getReactants() == std::vector<std::size_t>{0}) {
            factors.push_back(reaction.getFactor());
        }
    }
    REQUIRE(factors.size() == 1);
    CHECK_THAT(factors.front(), Catch::Matchers::WithinRel(2.0, 1e-12));
}

TEST_CASE("CompiledRateLaw avg and TableFunction avoid wide-span overflow",
          "[correctness][math]") {
    compile::SymbolTable symbols;
    compile::RateEvaluationContext ctx;
    ctx.time = 1e308;

    const auto avgExpr = ast::Expression::function(
        "avg", {ast::Expression::identifier("time"), ast::Expression::identifier("time")});
    const auto compiledAvg = compile::CompiledRateLaw::compile(avgExpr, symbols);
    const double avgVal = compiledAvg.evaluate(ctx);
    CHECK(std::isfinite(avgVal));
    CHECK_THAT(avgVal, Catch::Matchers::WithinRel(1e308, 1e-12));

    // Three copies of DBL_MAX overflow naive sum(v / 3) due to upward rounding.
    const double dblMax = std::numeric_limits<double>::max();
    const auto avgMax3 = ast::Expression::function(
        "avg", {ast::Expression::number(dblMax),
                ast::Expression::number(dblMax),
                ast::Expression::number(dblMax)});
    const double avgMax3Val = compile::CompiledRateLaw::compile(avgMax3, symbols).evaluate(ctx);
    CHECK(std::isfinite(avgMax3Val));
    CHECK_THAT(avgMax3Val, Catch::Matchers::WithinRel(dblMax, 1e-12));

    // Finite prefix overflow before -inf must yield -inf, not NaN.
    const auto avgFiniteInf = ast::Expression::function(
        "avg", {ast::Expression::number(1e308),
                ast::Expression::number(1e308),
                ast::Expression::number(-std::numeric_limits<double>::infinity())});
    const double avgFiniteInfVal =
        compile::CompiledRateLaw::compile(avgFiniteInf, symbols).evaluate(ctx);
    CHECK(std::isinf(avgFiniteInfVal));
    CHECK(avgFiniteInfVal < 0.0);

    const auto tfunExpr = ast::Expression::tableFunction(
        {-1e308, 1e308}, {-1e308, 1e308}, "",
        ast::Expression::identifier("time"), "linear");
    const auto compiledTfun = compile::CompiledRateLaw::compile(tfunExpr, symbols);
    ctx.time = 0.0;
    const double midVal = compiledTfun.evaluate(ctx);
    CHECK(std::isfinite(midVal));
    CHECK_THAT(midVal, Catch::Matchers::WithinAbs(0.0, 1e-12));

    ctx.time = -1e308;
    CHECK_THAT(compiledTfun.evaluate(ctx), Catch::Matchers::WithinRel(-1e308, 1e-12));
    ctx.time = 1e308;
    CHECK_THAT(compiledTfun.evaluate(ctx), Catch::Matchers::WithinRel(1e308, 1e-12));
}

TEST_CASE("analyzeThermodynamics rejects overflowing tree edge residuals",
          "[correctness][energy][math]") {
    compile::energy::ThermodynamicGraph graph;
    graph.addReversibleEdge("A", "B", 1e308, 0.0);
    graph.addReversibleEdge("B", "C", 1e308, 0.0);
    const auto analysis = compile::energy::analyzeThermodynamics(graph, 1e-9);
    CHECK_FALSE(analysis.isEquilibriumCompatible);
    CHECK_FALSE(std::isfinite(analysis.maxEdgeResidual));
}

TEST_CASE("SSA throws explicitly when total propensity overflows finite range",
          "[correctness][ssa][math]") {
    auto model = parse(R"(
begin model
begin parameters
  k 1e308
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  r1: A() -> B() k
  r2: A() -> C() k
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);
    engine::OdeOptions opts;
    opts.method = "ssa";
    opts.tStart = 0.0;
    opts.tEnd = 1.0;
    opts.nSteps = 1;
    opts.seed = 1;
    REQUIRE_THROWS_WITH(
        integrator.integrate(opts),
        Catch::Matchers::ContainsSubstring("total propensity overflowed"));
}

TEST_CASE("steadyStateReached scales L2 derivative norm to avoid underflow",
          "[correctness][ode][math]") {
    auto model = parse(R"(
begin model
begin parameters
  k 1e-200
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  r1: 0 -> A() k
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);
    engine::OdeOptions opts;
    opts.method = "euler";
    opts.tStart = 0.0;
    opts.tEnd = 2.0;
    opts.nSteps = 2;
    opts.steadyState = true;
    opts.steadyStateTol = 1e-250;
    const auto result = integrator.integrate(opts);
    // |dy/dt| = 1e-200 >> steadyStateTol (1e-250); must not falsely stop at t=1.
    REQUIRE(result.timePoints.size() == 3);
    CHECK_THAT(result.timePoints.back(), Catch::Matchers::WithinAbs(2.0, 1e-12));

    // 4 species each with derivative 1e308 => true dx = 5e307 < 1e308; must not
    // overflow maxAbs * sqrt(4) to +inf before dividing by nSpecies.
    auto modelLarge = parse(R"(
begin model
begin parameters
  k 1e308
end parameters
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species
  A() 1
  B() 1
  C() 1
  D() 1
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  r1: 0 -> A() k
  r2: 0 -> B() k
  r3: 0 -> C() k
  r4: 0 -> D() k
end reaction rules
end model
)");
    REQUIRE(modelLarge != nullptr);
    engine::NetworkGenerator genLarge(*modelLarge);
    auto netLarge = genLarge.generateNative();
    engine::OdeIntegrator intLarge(*modelLarge, netLarge);
    engine::OdeOptions optsLarge;
    optsLarge.method = "euler";
    optsLarge.tStart = 0.0;
    optsLarge.tEnd = 2e-308;
    optsLarge.nSteps = 2;
    optsLarge.steadyState = true;
    optsLarge.steadyStateTol = 1e308;
    const auto resLarge = intLarge.integrate(optsLarge);
    // True dx = 5e307 < steadyStateTol (1e308), so it must stop at the first step.
    REQUIRE(resLarge.timePoints.size() == 2);
}

TEST_CASE("eventAssignmentValue treats NaN if-condition as falsy and handles wide distrib_uniform",
          "[correctness][events][math]") {
    auto model = parse(R"(
begin model
begin parameters
  p_if 0
  p_uni 0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules Aobs A()
end observables
begin functions
  f_if() = p_if
  f_uni() = p_uni
end functions
begin reaction rules
  r1: A() -> A() 0
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    model->setEventFormatVersion(1);
    ast::Event evIf;
    evIf.id = "ev_nan_if";
    evIf.trigger = ast::Expression::binary(
        ">=", ast::Expression::identifier("time"), ast::Expression::number(0.5));
    evIf.assignments.push_back(ast::EventAssignment{
        "p_if",
        ast::Expression::function(
            "if",
            {ast::Expression::binary(
                 ">",
                 ast::Expression::function("sqrt", {ast::Expression::number(-1.0)}),
                 ast::Expression::number(0.0)),
             ast::Expression::function(
                 "distrib_uniform",
                 {ast::Expression::number(10.0), ast::Expression::number(20.0)}),
             ast::Expression::number(42.0)})});
    evIf.assignments.push_back(ast::EventAssignment{
        "p_uni",
        ast::Expression::function(
            "distrib_uniform",
            {ast::Expression::number(-1e308), ast::Expression::number(1e308)})});
    model->addEvent(std::move(evIf));

    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);
    engine::OdeOptions opts;
    opts.method = "cvode";
    opts.tStart = 0.0;
    opts.tEnd = 1.0;
    opts.nSteps = 2;
    opts.seed = 12345;
    const auto result = integrator.integrate(opts);

    REQUIRE_FALSE(result.functions.empty());
    REQUIRE(result.functions.back().size() >= 2);
    CHECK_THAT(result.functions.back()[0], Catch::Matchers::WithinAbs(42.0, 1e-12));
    const double uniVal = result.functions.back()[1];
    CHECK(std::isfinite(uniVal));
    CHECK(uniVal >= -1e308);
    CHECK(uniVal < 1e308);
}

TEST_CASE("OdeIntegrator outputTimes avoids overflow on wide finite time spans",
          "[correctness][ode][math]") {
    auto model = parse(R"(
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  r1: A() -> A() 0
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);
    engine::OdeOptions opts;
    opts.method = "euler";
    opts.tStart = -1e308;
    opts.tEnd = 1e308;
    opts.nSteps = 2;
    const auto result = integrator.integrate(opts);
    REQUIRE(result.timePoints.size() == 3);
    CHECK(std::isfinite(result.timePoints[0]));
    CHECK(std::isfinite(result.timePoints[1]));
    CHECK(std::isfinite(result.timePoints[2]));
    CHECK_THAT(result.timePoints[0], Catch::Matchers::WithinRel(-1e308, 1e-12));
    CHECK_THAT(result.timePoints[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(result.timePoints[2], Catch::Matchers::WithinRel(1e308, 1e-12));
}

TEST_CASE("CVODE handles piecewise clock-dependent root surfaces starting identically at zero",
          "[correctness][ode][cvode][rootfinder]") {
    // Mirrors mt_music_sequencer.bngl: harmonic oscillators centered at offset=50
    // whose comparison surfaces dc1()=-freq1()*(Voice1-offset) and
    // dc3()=-freq3()*(Voice3-offset) start identically at 0.0 at t=0 and embed
    // piecewise observable-clock switches (ObsTime < 4). Amplitude 25 keeps
    // populations strictly positive so the exact analytical piecewise rotation
    // 50 + 25*sin(phi(t)), 50 + 25*cos(phi(t)) holds over [0, 8].
    auto model = parse(R"(
begin model
begin parameters
    fA 1.000
    fE 1.498
    fF 1.587
    fC 1.189
    offset 50.0
end parameters
begin molecule types
    V1s()
    V1c()
    V3s()
    V3c()
    Timer()
end molecule types
begin seed species
    V1s() 50
    V1c() 75
    V3s() 50
    V3c() 75
    Timer() 0
end seed species
begin observables
    Molecules Voice1 V1s()
    Molecules V1c    V1c()
    Molecules Voice3 V3s()
    Molecules V3c    V3c()
    Molecules ObsTime Timer()
end observables
begin functions
    is_Am() = if(ObsTime < 4, 1, 0)
    is_F()  = if(ObsTime >= 4, 1, 0)
    freq1() = is_Am() * fA + is_F() * fF
    freq3() = is_Am() * fE + is_F() * fC
    ds1() = freq1() * (V1c - offset)
    dc1() = -freq1() * (Voice1 - offset)
    ds3() = freq3() * (V3c - offset)
    dc3() = -freq3() * (Voice3 - offset)
    rateV1sU() = if(ds1() > 0, ds1(), 0)
    rateV1sD() = if(ds1() < 0, -ds1() / max(Voice1, 0.01), 0)
    rateV1cU() = if(dc1() > 0, dc1(), 0)
    rateV1cD() = if(dc1() < 0, -dc1() / max(V1c, 0.01), 0)
    rateV3sU() = if(ds3() > 0, ds3(), 0)
    rateV3sD() = if(ds3() < 0, -ds3() / max(Voice3, 0.01), 0)
    rateV3cU() = if(dc3() > 0, dc3(), 0)
    rateV3cD() = if(dc3() < 0, -dc3() / max(V3c, 0.01), 0)
end functions
begin reaction rules
    0 -> V1s() rateV1sU()
    V1s() -> 0 rateV1sD()
    0 -> V1c() rateV1cU()
    V1c() -> 0 rateV1cD()
    0 -> V3s() rateV3sU()
    V3s() -> 0 rateV3sD()
    0 -> V3c() rateV3cU()
    V3c() -> 0 rateV3cD()
    0 -> Timer() 1
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    engine::NetworkGenerator generator(*model);
    auto network = generator.generateNative();
    engine::OdeIntegrator integrator(*model, network);
    engine::OdeOptions opts;
    opts.method = "cvode";
    opts.tStart = 0.0;
    opts.tEnd = 8.0;
    opts.nSteps = 160;
    opts.rtol = 1e-10;
    opts.atol = 1e-12;
    const auto result = integrator.integrate(opts);

    REQUIRE(result.timePoints.size() == 161);
    for (std::size_t i = 0; i < result.timePoints.size(); ++i) {
        const double t = result.timePoints[i];
        const double phi1 = (t <= 4.0) ? (1.000 * t) : (4.000 + 1.587 * (t - 4.0));
        const double phi3 = (t <= 4.0) ? (1.498 * t) : (5.992 + 1.189 * (t - 4.0));
        CHECK_THAT(result.observables[i][0],
                   Catch::Matchers::WithinAbs(50.0 + 25.0 * std::sin(phi1), 1e-6));
        CHECK_THAT(result.observables[i][1],
                   Catch::Matchers::WithinAbs(50.0 + 25.0 * std::cos(phi1), 1e-6));
        CHECK_THAT(result.observables[i][2],
                   Catch::Matchers::WithinAbs(50.0 + 25.0 * std::sin(phi3), 1e-6));
        CHECK_THAT(result.observables[i][3],
                   Catch::Matchers::WithinAbs(50.0 + 25.0 * std::cos(phi3), 1e-6));
        CHECK_THAT(result.observables[i][4], Catch::Matchers::WithinAbs(t, 1e-9));
    }
}

TEST_CASE("CVODE and IDA survive close zero-plateau roots at t=0 and still localize later crossings",
          "[correctness][ode][cvode][ida][rootfinder]") {
    // Directly exercises the CV_ILL_INPUT / CLOSERT regime independent of state
    // scaling: A and C start 1 ULP below 50 while B sits at 50 (ULP zero plateau),
    // causing multiple root hits within reinitTol near t=0; meanwhile f() sits
    // identically at 0.0 on [0, 1] and crosses 0 cleanly at t=2. Even with
    // nSteps=1 over [0, 4], the solver must advance past the zero plateau without
    // CV_ILL_INPUT and still catch the t=2 crossing so Out(4) = 10*(4-2) = 20.
    const char* bngl = R"(
begin model
begin parameters
    offset 50.0
end parameters
begin molecule types
    A()
    B()
    C()
    Timer()
    Out()
    Alg()
end molecule types
begin seed species
    A() 49.999999999999993
    B() 50
    C() 49.999999999999993
    Timer() 0
    Out() 0
    Alg() 0
end seed species
begin observables
    Molecules Aobs A()
    Molecules Bobs B()
    Molecules Cobs C()
    Molecules ObsTime Timer()
    Molecules OutObs Out()
    Molecules AlgObs Alg()
end observables
begin functions
    gA() = -(Aobs - offset)
    gB() = -(Bobs - offset)
    gC() = -(Cobs - offset)
    rA() = if(gA() > 0, 74.9, 74.9)
    rB() = if(gB() > 0, 59.45, 59.45)
    rC() = if(gC() > 0, 50.0, 50.0)
    delayedRamp() = if(ObsTime < 1, 0, ObsTime - 2)
    rOut() = if(delayedRamp() > 0, 10, 0)
end functions
begin reaction rules
    0 -> A() rA()
    0 -> B() rB()
    0 -> C() rC()
    0 -> Timer() 1
    0 -> Out() rOut()
end reaction rules
end model
)";
    {
        auto model = parse(bngl);
        REQUIRE(model != nullptr);
        engine::NetworkGenerator generator(*model);
        auto network = generator.generateNative();
        engine::OdeIntegrator integrator(*model, network);
        engine::OdeOptions opts;
        opts.method = "cvode";
        opts.tStart = 0.0;
        opts.tEnd = 4.0;
        opts.nSteps = 1;
        opts.rtol = 1e-10;
        opts.atol = 1e-12;
        const auto result = integrator.integrate(opts);
        REQUIRE(result.timePoints.size() == 2);
        CHECK_THAT(result.observables.back()[4], Catch::Matchers::WithinAbs(20.0, 1e-7));
    }
    {
        auto model = parse(bngl);
        REQUIRE(model != nullptr);
        engine::NetworkGenerator generator(*model);
        auto network = generator.generateNative();
        engine::OdeIntegrator integrator(*model, network);
        integrator.setAlgebraicRules({{"AlgObs", "AlgObs - 2 * OutObs"}});
        engine::OdeOptions opts;
        opts.method = "cvode";
        opts.tStart = 0.0;
        opts.tEnd = 4.0;
        opts.nSteps = 1;
        opts.rtol = 1e-9;
        opts.atol = 1e-12;
        const auto result = integrator.integrate(opts);
        REQUIRE(result.timePoints.size() == 2);
        CHECK_THAT(result.observables.back()[4], Catch::Matchers::WithinAbs(20.0, 1e-7));
        CHECK_THAT(result.observables.back()[5], Catch::Matchers::WithinAbs(40.0, 1e-7));
    }
}

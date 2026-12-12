#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "NFinput.hh"
#include "NFinput_fromAst.hh"
#include "NFcore.hh"
#include "NFcore/profile.hh"
#include "compartment.hh"
#include "NFutil.hh"
#include "io/XmlWriter.hpp"
#include "parser/BNGAstVisitor.hpp"
#include "driver.hh"
#include "seed.hh"
#include "nfsim_native_reader.hh"

namespace {

const char* kReversibleBngl = R"(
begin molecule types
A()
B()
end molecule types
begin seed species
A() 20
end seed species
begin reaction rules
A() -> B() 2.0
B() -> A() 1.0
end reaction rules
)";

NFcore::System* buildSystem(bng::ast::Model& model) {
    int suggestedTraversalLimit = 0;
    return NFinput::buildSystemFromAst(
        model, false, 100, false, suggestedTraversalLimit);
}

int countOf(NFcore::System* system, const std::string& typeName) {
    NFcore::MoleculeType* mt = system->getMoleculeTypeByName(typeName);
    REQUIRE(mt != nullptr);
    return mt->getMoleculeCount();
}

std::uint64_t fireTotal(NFcore::System* system) {
    std::uint64_t total = 0;
    for (NFcore::ReactionClass* rxn : system->getAllReactions())
        total += static_cast<std::uint64_t>(rxn->getFireCounter());
    return total;
}

struct DriverCase {
    std::unique_ptr<NFcore::System> system;
    NFcore2::NativeModelSnapshot snapshot;
    std::unique_ptr<NFcore2::LegacyLoweringResult> lowered;
    std::vector<NFcore2::SsaMemberSignature> signatures;
    std::unique_ptr<NFcore2::SsaDriver> driver;
};

std::unique_ptr<DriverCase> makeDriverCase(bng::ast::Model& model) {
    auto result = std::make_unique<DriverCase>();
    result->system.reset(buildSystem(model));
    REQUIRE(result->system != nullptr);
    result->snapshot = NFcore2::snapshotLegacyNFsim(*result->system);
    result->lowered = std::make_unique<NFcore2::LegacyLoweringResult>(
        NFcore2::lowerLegacyNFsim(*result->system));
    REQUIRE(result->lowered->fallback_rule_count == 0u);
    REQUIRE(result->lowered->rules.size() == result->snapshot.rules.size());
    for (std::size_t i = 0; i < result->lowered->rules.size(); ++i) {
        REQUIRE(result->lowered->rules[i].supported());
        NFcore2::SsaMemberSignature sig;
        sig.family = result->lowered->rules[i].family;
        sig.member = result->lowered->rules[i].member;
        for (std::uint32_t type : result->snapshot.rules[i].reactant_types)
            sig.reactantTypes.push_back(NFcore2::MoleculeTypeId(type));
        result->signatures.push_back(sig);
    }
    result->driver = std::make_unique<NFcore2::SsaDriver>(
        result->lowered->executable, result->signatures);
    NFcore2::seedStateFromSystem(*result->system, result->snapshot,
                                result->driver->state());
    return result;
}

NFcore2::MoleculeTypeId moleculeType(const DriverCase& c,
                                     const std::string& name) {
    for (std::size_t i = 0; i < c.snapshot.molecule_types.size(); ++i)
        if (c.snapshot.molecule_types[i].name == name)
            return NFcore2::MoleculeTypeId(static_cast<std::uint32_t>(i));
    throw std::runtime_error("unknown molecule type: " + name);
}

std::size_t liveInCompartment(const DriverCase& c,
                              NFcore2::MoleculeTypeId type,
                              const std::string& compartment) {
    const NFcore2::MoleculeStore& store = c.driver->state().molecules(type);
    const std::uint32_t id = NFcore2::nativeCompartmentId(compartment);
    std::size_t count = 0;
    for (NFcore2::MoleculeHandle handle : store.liveHandles())
        if (store.compartment(handle) == id) ++count;
    return count;
}

std::size_t bondedMolecules(const DriverCase& c,
                            NFcore2::MoleculeTypeId type) {
    const NFcore2::MoleculeStore& store = c.driver->state().molecules(type);
    std::size_t count = 0;
    for (NFcore2::MoleculeHandle handle : store.liveHandles())
        for (std::uint16_t slot = 0; slot < store.bondSlotCount(); ++slot)
            if (store.bondRef(handle, slot).valid()) { ++count; break; }
    return count;
}

} // namespace

TEST_CASE("NFcore2 driver matches NFcore ensemble on reversible isomerization") {
    auto model = bng::parser::parseModel(kReversibleBngl);
    REQUIRE(model != nullptr);

    // Lower once from a representative system; the executable model is
    // immutable and shared across driver trajectories.
    std::unique_ptr<NFcore::System> proto(buildSystem(*model));
    REQUIRE(proto != nullptr);
    const NFcore2::NativeModelSnapshot snapshot =
        NFcore2::snapshotLegacyNFsim(*proto);
    const NFcore2::LegacyLoweringResult lowered =
        NFcore2::lowerLegacyNFsim(*proto);
    REQUIRE(lowered.fallback_rule_count == 0u);
    REQUIRE(lowered.rules.size() == snapshot.rules.size());

    std::vector<NFcore2::SsaMemberSignature> sigs;
    for (std::size_t i = 0; i < lowered.rules.size(); ++i) {
        REQUIRE(lowered.rules[i].supported());
        NFcore2::SsaMemberSignature sig;
        sig.family = lowered.rules[i].family;
        sig.member = lowered.rules[i].member;
        for (std::uint32_t t : snapshot.rules[i].reactant_types)
            sig.reactantTypes.push_back(NFcore2::MoleculeTypeId(t));
        sigs.push_back(sig);
    }

    const double tEnd = 10.0;
    const int runs = 60;
    double sumLegacyB = 0.0, sumDriverB = 0.0;
    double sumLegacyEvents = 0.0, sumDriverEvents = 0.0;

    for (int run = 0; run < runs; ++run) {
        // NFcore trajectory from a fresh system.
        std::unique_ptr<NFcore::System> legacy(buildSystem(*model));
        REQUIRE(legacy != nullptr);
        legacy->prepareForSimulation();
        legacy->seedRNG(static_cast<unsigned int>(5000 + run));
        legacy->stepTo(tEnd);
        const int legacyA = countOf(legacy.get(), "A");
        const int legacyB = countOf(legacy.get(), "B");
        REQUIRE(legacyA + legacyB == 20);
        sumLegacyB += legacyB;
        sumLegacyEvents += static_cast<double>(fireTotal(legacy.get()));

        // NFcore2 trajectory seeded from a fresh system's initial state.
        std::unique_ptr<NFcore::System> seed(buildSystem(*model));
        REQUIRE(seed != nullptr);
        NFcore2::SsaDriver driver(lowered.executable, sigs);
        NFcore2::seedStateFromSystem(*seed, snapshot, driver.state());
        NFcore2::SsaDriverOptions opts;
        opts.tEnd = tEnd;
        opts.seed = static_cast<std::uint64_t>(5000 + run);
        const NFcore2::SsaDriverResult result = driver.run(opts);
        const std::size_t driverA =
            driver.state().molecules(NFcore2::MoleculeTypeId(0)).liveCount();
        const std::size_t driverB =
            driver.state().molecules(NFcore2::MoleculeTypeId(1)).liveCount();
        REQUIRE(driverA + driverB == 20u);
        sumDriverB += static_cast<double>(driverB);
        sumDriverEvents += static_cast<double>(result.events);
    }

    const double meanLegacyB = sumLegacyB / runs;
    const double meanDriverB = sumDriverB / runs;
    // Both engines estimate equilibrium P(B) = 2/3 (20 particles -> 13.33).
    // Cross-engine tolerance spans several SEMs of either ensemble.
    CHECK_THAT(meanLegacyB, Catch::Matchers::WithinAbs(40.0 / 3.0, 0.8));
    CHECK_THAT(meanDriverB, Catch::Matchers::WithinAbs(40.0 / 3.0, 0.8));
    CHECK_THAT(meanDriverB, Catch::Matchers::WithinAbs(meanLegacyB, 0.8));

    const double meanLegacyEvents = sumLegacyEvents / runs;
    const double meanDriverEvents = sumDriverEvents / runs;
    CHECK(meanLegacyEvents > 0.0);
    CHECK_THAT(meanDriverEvents,
               Catch::Matchers::WithinRel(meanLegacyEvents, 0.2));
}

TEST_CASE("NFcore2 creates products in the reaction compartment") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 10.0
end parameters
begin compartments
    EC 3 1.0
    PM 2 1.0 EC
    CP 3 1.0 PM
end compartments
begin molecule types
    A()
    C()
end molecule types
begin seed species
    A()@EC 10
    A()@PM 10
    A()@CP 10
end seed species
begin reaction rules
    synth: A() -> A() + C() k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 10.0;
    options.seed = 123;
    c->driver->run(options);
    const NFcore2::MoleculeTypeId type = moleculeType(*c, "C");
    CHECK(liveInCompartment(*c, type, "EC") > 0);
    CHECK(liveInCompartment(*c, type, "PM") > 0);
    CHECK(liveInCompartment(*c, type, "CP") > 0);
}

TEST_CASE("NFcore2 seeds molecule compartments over the species compartment") {
    auto model = bng::parser::parseModel(R"(
begin compartments
    EC 3 1.0
    PM 2 1.0 EC
end compartments
begin molecule types
    L(r)
    R(l)
end molecule types
begin seed species
    L(r!1)@EC.R(l!1)@PM 4
end seed species
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    CHECK(liveInCompartment(*c, moleculeType(*c, "L"), "EC") == 4u);
    CHECK(liveInCompartment(*c, moleculeType(*c, "R"), "PM") == 4u);
}

TEST_CASE("NFcore2 MoveConnected moves only the primary compartment") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin compartments
    c1 3 1.0
    c2 3 1.0
end compartments
begin molecule types
    A(site)
    B(site)
end molecule types
begin seed species
    A(site!1)@c1.B(site!1)@c1 1
end seed species
begin reaction rules
    A(site!1)@c1.B(site!1)@c1 -> A(site!1)@c2.B(site!1)@c1 k MoveConnected
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 10.0;
    options.seed = 17;
    c->driver->run(options);
    CHECK(liveInCompartment(*c, moleculeType(*c, "A"), "c2") == 1u);
    CHECK(liveInCompartment(*c, moleculeType(*c, "B"), "c1") == 1u);
}

TEST_CASE("NFcore2 MoveConnected can relocate a non-root pattern molecule") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin compartments
    c1 3 1.0
    c2 3 1.0
end compartments
begin molecule types
    A(site)
    B(site)
end molecule types
begin seed species
    A(site!1)@c1.B(site!1)@c1 1
end seed species
begin reaction rules
    A(site!1)@c1.B(site!1)@c1 -> A(site!1)@c1.B(site!1)@c2 k MoveConnected
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 10.0;
    options.seed = 17;
    c->driver->run(options);
    // B is the primary molecule and moves to c2.  A is an explicitly mapped
    // pattern molecule, so MoveConnected excludes it and it stays in c1.
    CHECK(liveInCompartment(*c, moleculeType(*c, "B"), "c2") == 1u);
    CHECK(liveInCompartment(*c, moleculeType(*c, "A"), "c1") == 1u);
}

TEST_CASE("NFcore2 binds only compartment-compatible reactants") {
    const auto bound = [](const std::string& bCompartment) {
        auto model = bng::parser::parseModel("\n"
            "begin parameters\n k 1.0\nend parameters\n"
            "begin compartments\n EC 3 1.0\n PM 2 1.0 EC\n CP 3 1.0 PM\nend compartments\n"
            "begin molecule types\n A(b)\n B(a)\nend molecule types\n"
            "begin seed species\n A(b)@EC 10\n B(a)@" + bCompartment + " 10\nend seed species\n"
            "begin reaction rules\n bind: A(b) + B(a) -> A(b!1).B(a!1) k\nend reaction rules\n");
        REQUIRE(model != nullptr);
        auto c = makeDriverCase(*model);
        NFcore2::SsaDriverOptions options;
        options.tEnd = 1.0;
        options.seed = 7;
        c->driver->run(options);
        return bondedMolecules(*c, moleculeType(*c, "A"));
    };
    CHECK(bound("PM") > 0u); // directly adjacent surface/volume pair
    CHECK(bound("CP") == 0u); // separated by PM
}

TEST_CASE("NFcore2 refuses mixed, non-adjacent, and unusual-dimension placements") {
    const auto bound = [](const std::string& compartments,
                          const std::string& seedA,
                          const std::string& seedB) {
        auto model = bng::parser::parseModel(std::string(
            "begin parameters\n k 1.0\nend parameters\n") +
            "begin compartments\n" + compartments + "end compartments\n" +
            "begin molecule types\n A(b)\n B(a)\nend molecule types\n" +
            "begin seed species\n " + seedA + " 10\n " + seedB +
            " 10\nend seed species\n" +
            "begin reaction rules\n bind: A(b) + B(a) -> A(b!1).B(a!1) k\nend reaction rules\n");
        REQUIRE(model != nullptr);
        auto c = makeDriverCase(*model);
        NFcore2::SsaDriverOptions options;
        options.tEnd = 1.0;
        options.seed = 7;
        c->driver->run(options);
        return bondedMolecules(*c, moleculeType(*c, "A"));
    };
    // V1/PM1 is one adjacent volume/surface pair; V2 is a separate volume.
    const std::string pair = " V1 3 1.0\n PM1 2 1.0 V1\n V2 3 1.0\n";
    CHECK(bound(pair, "A(b)@V1", "B(a)") == 0u);       // placed/unplaced mix
    CHECK(bound(pair, "A(b)@V1", "B(a)@PM1") > 0u);    // adjacent surface/volume
    CHECK(bound(pair, "A(b)@V2", "B(a)@PM1") == 0u);   // non-adjacent surface/volume
    CHECK(bound(" L 1 1.0\n", "A(b)@L", "B(a)@L") == 0u); // 1-D compartment
    CHECK(bound(" L 0 1.0\n", "A(b)@L", "B(a)@L") == 0u); // 0-D compartment
}

TEST_CASE("NFcore2 honors explicit product compartments") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin compartments
    c1 3 1.0
    c2 3 1.0
end compartments
begin molecule types
    A()
    C()
end molecule types
begin seed species
    A()@c1 10
end seed species
begin reaction rules
    synth: A()@c1 -> A()@c1 + C()@c2 k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 10.0;
    options.seed = 123;
    c->driver->run(options);
    const NFcore2::MoleculeTypeId type = moleculeType(*c, "C");
    CHECK(liveInCompartment(*c, type, "c1") == 0u);
    CHECK(liveInCompartment(*c, type, "c2") > 0u);
}

TEST_CASE("NFcore2 state change on non-root pattern molecule is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t~u~p)
end molecule types
begin seed species
    A(s!1).B(t~u!1) 4
end seed species
begin reaction rules
    A(s!1).B(t~u!1) -> A(s!1).B(t~p!1) k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 1.0;
    options.seed = 9;
    c->driver->run(options);
    CHECK(countOf(c->system.get(), "B") == 4);
}

TEST_CASE("NFcore2 deletion of non-root pattern molecule is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t)
end molecule types
begin seed species
    A(s!1).B(t!1) 4
end seed species
begin reaction rules
    A(s!1).B(t!1) -> A(s) k DeleteMolecules
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    NFcore2::SsaDriverOptions options;
    options.tEnd = 10.0;
    options.seed = 11;
    options.maxEvents = 2;
    c->driver->run(options);
    CHECK(c->driver->state().molecules(moleculeType(*c, "B")).liveCount() <= 2);
}

TEST_CASE("NFcore2 binding on non-root pattern molecule is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t)
    C(u)
end molecule types
begin seed species
    A(s!1).B(t!1) 4
    C(u) 4
end seed species
begin reaction rules
    A(s!1).B(t!1) + C(u) -> A(s!1).B(t!1!2).C(u!2) k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    (void)c;
}

TEST_CASE("NFcore2 molecule creation on non-root pattern molecule is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t)
    C(u)
end molecule types
begin seed species
    A(s!1).B(t!1) 4
end seed species
begin reaction rules
    A(s!1).B(t!1) -> A(s!1).B(t!1).C(u) k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    (void)c;
}

TEST_CASE("NFcore2 bond deletion on non-root pattern molecule is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t)
end molecule types
begin seed species
    A(s!1).B(t!1) 4
end seed species
begin reaction rules
    A(s!1).B(t!1) -> A(s) + B(t) k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    (void)c;
}

TEST_CASE("NFcore2 state change plus bond change on non-root is supported") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A(s)
    B(t~u~p, u)
    C(v)
end molecule types
begin seed species
    A(s!1).B(t~u!1, u) 4
    C(v) 4
end seed species
begin reaction rules
    A(s!1).B(t~u!1, u) + C(v) -> A(s!1).B(t~p!1, u!2).C(v!2) k
end reaction rules
)");
    REQUIRE(model != nullptr);
    auto c = makeDriverCase(*model);
    (void)c;
}

TEST_CASE("Round 12 math audit: NFutil::RANDOM_INT avoids signed overflow UB") {
    NFutil::SEED_RANDOM(12345UL);
    for (int i = 0; i < 64; ++i) {
        const int v = NFutil::RANDOM_INT(10UL, 20UL);
        REQUIRE(v >= 10);
        REQUIRE(v < 20);
    }
    REQUIRE(NFutil::RANDOM_INT(5UL, 5UL) == 5);
    REQUIRE(NFutil::RANDOM_INT(9UL, 3UL) == 9);
    const unsigned long huge =
        static_cast<unsigned long>(std::numeric_limits<int>::max()) + 1000UL;
    const int clamped = NFutil::RANDOM_INT(huge, huge);
    REQUIRE(clamped == std::numeric_limits<int>::max());
    const unsigned long maxUl = std::numeric_limits<unsigned long>::max();
    for (int i = 0; i < 64; ++i) {
        const int wide = NFutil::RANDOM_INT(0UL, maxUl);
        REQUIRE(wide >= 0);
        const int shifted = NFutil::RANDOM_INT(
            static_cast<unsigned long>(std::numeric_limits<int>::max()) - 10UL,
            maxUl);
        REQUIRE(shifted >= std::numeric_limits<int>::max() - 10);
    }
    REQUIRE(NFutil::RANDOM_INT(huge, maxUl) == std::numeric_limits<int>::max());
}

TEST_CASE("Round 12 math audit: profileHistogramQuantile is exact and overflow-free") {
    constexpr unsigned long long kMaxUll = std::numeric_limits<unsigned long long>::max();
    unsigned long long hist[NFcore::PROFILE_HISTOGRAM_BUCKETS] = {};

    // Exact ceil(samples * numerator / denominator) when remainder * numerator > ULLONG_MAX
    // and where 53-bit IEEE-754 double/long double loses precision:
    // samples = (1<<62) - 1, numerator = (1<<60) + 1, denominator = (1<<62)
    // exact product = (2^62 - 1)(2^60 + 1) = 2^122 + 2^62 - 2^60 - 1
    // dividing by 2^62 gives floor = 2^60, remainder = 2^62 - 2^60 - 1 > 0 -> ceil = 2^60 + 1.
    const unsigned long long samples = (1ULL << 62) - 1ULL;
    const unsigned long long numerator = (1ULL << 60) + 1ULL;
    const unsigned long long denominator = (1ULL << 62);
    const unsigned long long expectedRank = (1ULL << 60) + 1ULL;
    hist[1] = expectedRank - 1ULL;
    hist[2] = 1ULL;
    hist[3] = samples - expectedRank;
    // Bucket 1 has cumulative = expectedRank - 1 (< expectedRank), bucket 2 reaches expectedRank.
    REQUIRE(NFcore::profileHistogramQuantile(hist, samples, numerator, denominator) == 3ULL);

    // Saturation when ceil(samples * numerator / denominator) > ULLONG_MAX.
    unsigned long long satHist[NFcore::PROFILE_HISTOGRAM_BUCKETS] = {};
    satHist[5] = kMaxUll;
    REQUIRE(NFcore::profileHistogramQuantile(satHist, kMaxUll, 3ULL, 2ULL) == 31ULL);

    // Cumulative sum saturation (must not wrap around unsigned long long).
    unsigned long long wrapHist[NFcore::PROFILE_HISTOGRAM_BUCKETS] = {};
    wrapHist[1] = kMaxUll - 5ULL;
    wrapHist[2] = 100ULL;
    REQUIRE(NFcore::profileHistogramQuantile(wrapHist, kMaxUll, 1ULL, 1ULL) == 3ULL);

    // Last bucket (bucket == 64) must return kMaxUll without 1ULL << 64 shift UB.
    unsigned long long topHist[NFcore::PROFILE_HISTOGRAM_BUCKETS] = {};
    topHist[NFcore::PROFILE_HISTOGRAM_BUCKETS - 1] = 1ULL;
    REQUIRE(NFcore::profileHistogramQuantile(topHist, 1ULL, 1ULL, 1ULL) == kMaxUll);
}

TEST_CASE("Round 12 math audit: NFinput XML rejects NaN symmetry_factor and Arrhenius parameters") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    k 1.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 2
end seed species
begin reaction rules
    A() -> B() k
end reaction rules
)");
    REQUIRE(model != nullptr);
    const std::string baseXml = bng::io::XmlWriter::write(*model);
    auto runXml = [](const std::string& xml, const std::string& tag) -> NFcore::System* {
        const auto tmpPath =
            std::filesystem::temp_directory_path() / ("bng3_round12_" + tag + ".xml");
        {
            std::ofstream out(tmpPath);
            out << xml;
        }
        int suggestedLimit = 0;
        NFcore::System* sys = nullptr;
        try {
            sys = NFinput::initializeFromXML(
                tmpPath.string(), false, 100, false, suggestedLimit);
        } catch (...) {
            std::error_code ec;
            std::filesystem::remove(tmpPath, ec);
            throw;
        }
        std::error_code ec;
        std::filesystem::remove(tmpPath, ec);
        return sys;
    };

    // Mutate symmetry_factor to NaN -> must be rejected (nullptr) by NFinput.cpp guard.
    std::string nanSymXml = baseXml;
    const auto rulePos = nanSymXml.find("<ReactionRule ");
    REQUIRE(rulePos != std::string::npos);
    nanSymXml.insert(rulePos + std::string("<ReactionRule ").size(), "symmetry_factor=\"NaN\" ");
    std::unique_ptr<NFcore::System> nanSymSys(runXml(nanSymXml, "nan_sym"));
    REQUIRE(nanSymSys == nullptr);

    // Energy model XML: mutate Arrhenius phi and Ea0 expressions to 0/0 (NaN) -> must be rejected.
    auto energyModel = bng::parser::parseModel(R"(
begin parameters
    phi 0.5
    Ea0 1.0
    gf -2.0
    g_coop -1.0
end parameters
begin molecule types
    A(b, c~0~1)
    B(b)
end molecule types
begin seed species
    A(b, c~0) 5
    A(b, c~1) 5
    B(b) 10
end seed species
begin energy patterns
    A(b!1).B(b!1) gf
    A(b!1, c~1).B(b!1) g_coop
end energy patterns
begin reaction rules
    A(b) + B(b) <-> A(b!1).B(b!1) Arrhenius(phi, Ea0)
end reaction rules
)");
    REQUIRE(energyModel != nullptr);
    const std::string energyXml = bng::io::XmlWriter::write(*energyModel);

    auto mutateRateConstant = [&](const std::string& from, const std::string& to, const std::string& tag) {
        std::string xml = energyXml;
        const auto pos = xml.find(from);
        REQUIRE(pos != std::string::npos);
        xml.replace(pos, from.size(), to);
        std::unique_ptr<NFcore::System> sys(runXml(xml, tag));
        REQUIRE(sys == nullptr);
    };
    mutateRateConstant("value=\"phi\"", "value=\"1e308*10\"", "inf_phi");
    mutateRateConstant("value=\"Ea0\"", "value=\"1e308*10\"", "inf_ea0");
}

TEST_CASE("Round 12 math audit: compact Arrhenius binding handles RT == 0 without NaN or Inf") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    RT 0.0
    phi 0.5
    Ea0 1.0
    gf -2.0
    g_coop -1.0
end parameters
begin molecule types
    A(b, c)
    B(b)
    C(c)
end molecule types
begin seed species
    A(b, c) 5
    A(b, c!1).C(c!1) 5
    B(b) 10
end seed species
begin energy patterns
    A(b!1).B(b!1) gf
    A(b!1, c!2).B(b!1).C(c!2) g_coop
end energy patterns
begin reaction rules
    A(b) + B(b) <-> A(b!1).B(b!1) Arrhenius(phi, Ea0)
end reaction rules
)");
    REQUIRE(model != nullptr);
    int suggestedLimit = 0;
    std::unique_ptr<NFcore::System> system(
        NFinput::initializeFromModel(model.get(), false, 100, false, suggestedLimit));
    REQUIRE(system != nullptr);
    system->prepareForSimulation();
    const auto reactions = system->getAllReactions();
    // Compact path creates 2 EnergyRxnClass rules (1 fwd + 1 rev), not 4 expanded variants.
    REQUIRE(reactions.size() == 2);
    bool anyPositive = false;
    for (auto* rxn : reactions) {
        REQUIRE(rxn != nullptr);
        const double a = rxn->update_a();
        REQUIRE(std::isfinite(a));
        REQUIRE(a >= 0.0);
        if (a > 0.0) {
            anyPositive = true;
        }
    }
    REQUIRE(anyPositive);
}

TEST_CASE("Round 12 math audit: NFinput XML path rounds nextafter(0.5, 0) seed amount to 0") {
    auto model = bng::parser::parseModel(R"(
begin parameters
    a_below 0.49999999999999994
    a_half 0.5
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() a_below
    B() a_half
end seed species
begin reaction rules
    A() -> B() 1.0
end reaction rules
)");
    REQUIRE(model != nullptr);
    int suggestedTraversalLimit = 0;
    std::unique_ptr<NFcore::System> system(
        NFinput::initializeFromModel(model.get(), false, 100, false, suggestedTraversalLimit));
    REQUIRE(system != nullptr);
    REQUIRE(countOf(system.get(), "A") == 0);
    REQUIRE(countOf(system.get(), "B") == 1);
}

TEST_CASE("Round 12 math audit: zero-order volume refresh ignores non-positive and non-finite sizes") {
    auto model = bng::parser::parseModel(R"(
begin compartments
    C 3 2.0
end compartments
begin molecule types
    A()
end molecule types
begin seed species
    @C:A() 1
end seed species
begin reaction rules
    0 -> @C:A() 3.0
end reaction rules
)");
    REQUIRE(model != nullptr);
    std::unique_ptr<NFcore::System> system(buildSystem(*model));
    REQUIRE(system != nullptr);
    NFcore::Compartment* comp = system->getCompartment("C");
    REQUIRE(comp != nullptr);
    const auto reactions = system->getAllReactions();
    REQUIRE(reactions.size() == 1);
    const double baseline = reactions[0]->volumeConversionFactor;
    REQUIRE(baseline == Catch::Approx(2.0));

    comp->setSize(0.0);
    reactions[0]->refreshZeroOrderVolumeFactor();
    REQUIRE(reactions[0]->volumeConversionFactor == Catch::Approx(baseline));

    comp->setSize(-5.0);
    reactions[0]->refreshZeroOrderVolumeFactor();
    REQUIRE(reactions[0]->volumeConversionFactor == Catch::Approx(baseline));

    comp->setSize(std::numeric_limits<double>::quiet_NaN());
    reactions[0]->refreshZeroOrderVolumeFactor();
    REQUIRE(reactions[0]->volumeConversionFactor == Catch::Approx(baseline));

    comp->setSize(std::numeric_limits<double>::infinity());
    reactions[0]->refreshZeroOrderVolumeFactor();
    REQUIRE(reactions[0]->volumeConversionFactor == Catch::Approx(baseline));
}

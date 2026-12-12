#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "NFfunction/NFfunction.hh"
#include "ast/ExpressionBuiltins.hpp"
#include "ast/Model.hpp"
#include "compile/CompiledModel.hpp"
#include "engine/NetworkGenerator.hpp"
#include "io/SbmlReader.hpp"
#include "io/SbmlWriter.hpp"
#include "nfnext/population.hpp"
#include "parser/BNGAstVisitor.hpp"

using Catch::Approx;

namespace {

std::unique_ptr<bng::ast::Model> parseBnglModel(const std::string& bngl) {
    return bng::parser::parseModelSource(bngl, "math_audit_round5.bngl");
}

}  // namespace

TEST_CASE("NFsim tfun_interpolate_value handles NaN, mismatched lengths, exact knots, and extreme spans",
          "[math_audit_round5][nfsim][tfun]") {
    const double nan = std::numeric_limits<double>::quiet_NaN();

    SECTION("NaN query returns NaN instead of OOB read on increasing and decreasing tables") {
        const std::vector<double> incX{0.0, 1.0, 2.0};
        const std::vector<double> incY{10.0, 20.0, 30.0};
        CHECK(std::isnan(tfun_interpolate_value(incX, incY, "linear", nan)));
        CHECK(std::isnan(tfun_interpolate_value(incX, incY, "step", nan)));

        const std::vector<double> decX{2.0, 1.0, 0.0};
        const std::vector<double> decY{30.0, 20.0, 10.0};
        CHECK(std::isnan(tfun_interpolate_value(decX, decY, "linear", nan)));
        CHECK(std::isnan(tfun_interpolate_value(decX, decY, "step", nan)));
    }

    SECTION("Mismatched xs/ys lengths are bounded safely") {
        const std::vector<double> xs{0.0, 1.0, 2.0};
        const std::vector<double> ys{10.0};
        CHECK(tfun_interpolate_value(xs, ys, "linear", 1.5) == 10.0);
        CHECK(tfun_interpolate_value(xs, std::vector<double>{}, "linear", 1.0) == 0.0);
    }

    SECTION("Exact knot with extreme opposite y values avoids 0 * inf = NaN") {
        const std::vector<double> xs{0.0, 1.0, 2.0};
        const std::vector<double> ys{-1e308, 1e308, 0.0};
        CHECK(tfun_interpolate_value(xs, ys, "linear", 0.0) == -1e308);
        CHECK(tfun_interpolate_value(xs, ys, "linear", 1.0) == 1e308);
        CHECK(tfun_interpolate_value(xs, ys, "linear", 0.5) == Approx(0.0).margin(1e293));
    }

    SECTION("Extreme x span that overflows x1 - x0 interpolates without NaN") {
        const std::vector<double> xs{-1e308, 1e308};
        const std::vector<double> ys{10.0, 30.0};
        CHECK(tfun_interpolate_value(xs, ys, "linear", 0.0) == Approx(20.0));
        CHECK(tfun_interpolate_value(xs, ys, "linear", -1e308) == 10.0);
        CHECK(tfun_interpolate_value(xs, ys, "linear", 1e308) == 30.0);

        const std::vector<double> decX{1e308, -1e308};
        const std::vector<double> decY{30.0, 10.0};
        CHECK(tfun_interpolate_value(decX, decY, "linear", 0.0) == Approx(20.0));
    }

    SECTION("Flat y segments stay exact and underflowing alpha avoids 0 * inf = NaN") {
        const std::vector<double> flatX{0.0, 3.0};
        const std::vector<double> flatY{0.1, 0.1};
        CHECK(tfun_interpolate_value(flatX, flatY, "linear", 1.0) == 0.1);

        const double inf = std::numeric_limits<double>::infinity();
        const std::vector<double> infX{0.0, 1.0};
        const std::vector<double> infY{2.0, inf};
        // q = 1e-320 is distinct from x0 = 0.0, alpha = 1e-320 / 1.0 != 0,
        // while for huge span [0, 1e308] and q = 1e-20, alpha underflows to 0.0.
        const std::vector<double> hugeSpanX{0.0, 1e308};
        CHECK(tfun_interpolate_value(hugeSpanX, infY, "linear", 1e-20) == 2.0);
        CHECK(tfun_interpolate_value(infX, std::vector<double>{inf, inf}, "linear", 0.5) == inf);
    }
}

TEST_CASE("SbmlWriter 4-arg MM MathML lowering handles Km==0 and non-positive St/Et without NaN",
          "[math_audit_round5][sbml][mm4]") {
    auto model = parseBnglModel(
        "begin model\n"
        "begin parameters\n"
        "  kcat 2.0\n"
        "  Km 0.0\n"
        "end parameters\n"
        "begin molecule types\n"
        "  S()\n"
        "  E()\n"
        "  P()\n"
        "end molecule types\n"
        "begin seed species\n"
        "  S() 3\n"
        "  E() 5\n"
        "end seed species\n"
        "begin observables\n"
        "  Molecules S_obs S()\n"
        "  Molecules E_obs E()\n"
        "end observables\n"
        "begin functions\n"
        "  rate_mm4() = MM(kcat, Km, S_obs, E_obs)\n"
        "end functions\n"
        "begin reaction rules\n"
        "  S() -> P() 1\n"
        "end reaction rules\n"
        "end model\n");

    bng::engine::NetworkGenerator gen(*model);
    const auto network = gen.generate("math_audit_round5_mm4.bngl");
    const std::string sbmlXml = bng::io::SbmlWriter::write(*model, &network);
    REQUIRE(sbmlXml.find("<sbml") != std::string::npos);

    // Re-import the exported SBML and evaluate the lowered function expression
    // at Km == 0 (S < E, S == E, S > E, S == 0) and Km > 0.
    const auto tmpPath =
        std::filesystem::temp_directory_path() / "bng3_math_audit_round5_mm4.xml";
    {
        std::ofstream out(tmpPath);
        REQUIRE(out.good());
        out << sbmlXml;
    }
    const auto parsed = bng::io::SbmlReader::parse(tmpPath);
    std::error_code ec;
    std::filesystem::remove(tmpPath, ec);
    INFO("SbmlReader error: " << parsed.error);
    REQUIRE(parsed.success);
    std::string rateExprStr;
    for (const auto& [name, exprStr] : parsed.functions) {
        if (name == "rate_mm4") {
            rateExprStr = exprStr;
            break;
        }
    }
    REQUIRE(!rateExprStr.empty());
    const auto rateExpr = bng::parser::parseExpression(rateExprStr);

    auto evalAt = [&](double kcat, double km, double s, double e) {
        return rateExpr.evaluate(
            [&](const std::string& name) -> double {
                if (name == "kcat") return kcat;
                if (name == "Km") return km;
                if (name == "S_obs") return s;
                if (name == "E_obs") return e;
                return 0.0;
            });
    };

    // Km == 0: previously produced 0/0 = NaN for S <= E.
    CHECK(evalAt(2.0, 0.0, 3.0, 5.0) == Approx(6.0));
    CHECK(evalAt(2.0, 0.0, 5.0, 5.0) == Approx(10.0));
    CHECK(evalAt(2.0, 0.0, 7.0, 5.0) == Approx(10.0));
    CHECK(evalAt(2.0, 0.0, 0.0, 5.0) == 0.0);
    CHECK(evalAt(2.0, 0.0, 3.0, 0.0) == 0.0);
    CHECK(evalAt(2.0, 2.0, -1.0, 5.0) == 0.0);

    // Positive Km matches exact equilibrium complex rate.
    const double expected = bng::ast::builtins::evaluateMichaelisMenten4(2.0, 1.5, 3.0, 5.0);
    CHECK(evalAt(2.0, 1.5, 3.0, 5.0) == Approx(expected).epsilon(1e-12));

    // Negative Km branches match evaluateMichaelisMenten4 (disc < 0, b >= 0, b < 0).
    CHECK(evalAt(2.0, -0.5, 3.0, 5.0) ==
          Approx(bng::ast::builtins::evaluateMichaelisMenten4(2.0, -0.5, 3.0, 5.0)));
    CHECK(evalAt(2.0, -0.5, 10.0, 1.0) ==
          Approx(bng::ast::builtins::evaluateMichaelisMenten4(2.0, -0.5, 10.0, 1.0)).epsilon(1e-12));
    CHECK(evalAt(2.0, -0.5, 1.0, 10.0) ==
          Approx(bng::ast::builtins::evaluateMichaelisMenten4(2.0, -0.5, 1.0, 10.0)).epsilon(1e-12));
}

TEST_CASE("nfnext PopulationReaction handles duplicate species entries and NaN rates safely",
          "[math_audit_round5][nfnext][population]") {
    using namespace nfnext;

    SECTION("Duplicate consumed species cannot underflow-wrap uint64_t") {
        PopulationState state;
        const auto A = state.addSpecies("A", 1);
        PopulationReaction rxn;
        rxn.rate = 2.0;
        rxn.consume(A, 1);
        rxn.consume(A, 1);

        CHECK(rxn.propensity(state) == 0.0);
        const auto before = state.snapshot();
        CHECK_THROWS_AS(rxn.fire(state), PopulationError);
        CHECK(state.snapshot() == before);
    }

    SECTION("Duplicate consumed species aggregates combinatorial stoichiometry") {
        PopulationState state;
        const auto A = state.addSpecies("A", 5);
        PopulationReaction rxn;
        rxn.rate = 3.0;
        rxn.consume(A, 1);
        rxn.consume(A, 1);
        // C(5, 2) * 3.0 = 10 * 3.0 = 30.0 (not 5 * 5 * 3.0 = 75.0)
        CHECK(rxn.propensity(state) == Approx(30.0));
        rxn.fire(state);
        CHECK(state.count(A) == 3);
    }

    SECTION("Duplicate produced species cannot overflow-wrap uint64_t") {
        PopulationState state;
        const std::uint64_t maxVal = std::numeric_limits<std::uint64_t>::max();
        const auto A = state.addSpecies("A", maxVal - 1);
        PopulationReaction rxn;
        rxn.produce(A, 1);
        rxn.produce(A, 1);
        const auto before = state.snapshot();
        CHECK_THROWS_AS(rxn.fire(state), PopulationOverflow);
        CHECK(state.snapshot() == before);
    }

    SECTION("Catalytic consume+produce at UINT64_MAX does not spuriously overflow") {
        PopulationState state;
        const std::uint64_t maxVal = std::numeric_limits<std::uint64_t>::max();
        const auto A = state.addSpecies("A", maxVal);
        PopulationReaction rxn;
        rxn.consume(A, 1);
        rxn.produce(A, 1);
        REQUIRE_NOTHROW(rxn.fire(state));
        CHECK(state.count(A) == maxVal);
    }

    SECTION("NaN rate is propagated rather than swallowed as 0") {
        PopulationState state;
        const auto A = state.addSpecies("A", 0);
        PopulationReaction rxn;
        rxn.rate = std::numeric_limits<double>::quiet_NaN();
        rxn.consume(A, 1);
        CHECK(std::isnan(rxn.propensity(state)));
    }

    SECTION("Large stoichiometry near n uses binomial symmetry without intermediate overflow") {
        PopulationState state;
        const auto A = state.addSpecies("A", 1100);
        PopulationReaction rxn;
        rxn.rate = 2.0;
        rxn.consume(A, 1099);
        // C(1100, 1099) == 1100; naive loop through i=550 overflows double to +inf.
        CHECK(rxn.propensity(state) == Approx(2200.0));
    }

    SECTION("Zero rate returns 0 even when combinatorial factor overflows double") {
        PopulationState state;
        const auto A = state.addSpecies("A", 2000);
        PopulationReaction rxn;
        rxn.rate = 0.0;
        rxn.consume(A, 1000);
        // Must not compute 0.0 * (+inf) = NaN.
        CHECK(rxn.propensity(state) == 0.0);
    }

    SECTION("Zero-stoichiometry entries in fire do not resize PopulationState") {
        PopulationState state;
        const auto A = state.addSpecies("A", 5);
        PopulationReaction rxn;
        rxn.consume(A, 0);
        rxn.produce(99, 0);
        rxn.fire(state);
        CHECK(state.numSpecies() == 1);
        CHECK(state.count(A) == 5);
    }
}

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "ast/Expression.hpp"
#include "ast/ExpressionBuiltins.hpp"
#include "ast/ExpressionEval.hpp"
#include "ast/Function.hpp"
#include "ast/ParameterList.hpp"
#include "parser/BNGAstVisitor.hpp"

using namespace bng::ast;
using Catch::Matchers::WithinRel;

static double noResolver(const std::string& name) {
    throw std::runtime_error("Unknown identifier: " + name);
}

TEST_CASE("Parameter replacement invalidates transitive dependency caches", "[Expression][Parameters]") {
    ParameterList parameters;
    parameters.add(Parameter("base", Expression::number(2.0)));
    parameters.add(Parameter("alias", Expression::identifier("base")));
    parameters.add(Parameter("rate", Expression::binary(
        "*", Expression::identifier("alias"), Expression::number(3.0))));
    parameters.evaluateAll();
    REQUIRE(parameters.evaluate("rate") == 6.0);
    REQUIRE_FALSE(parameters.isTimeDependent("rate"));

    SECTION("static replacement clears dependent values without evaluateAll") {
        parameters.add(Parameter("base", Expression::number(4.0)));
        CHECK(parameters.evaluate("rate") == 12.0);
    }
    SECTION("static to dynamic replacement reclassifies all dependents") {
        parameters.add(Parameter("base", Expression::identifier("time")));
        parameters.evaluateAll();
        CHECK(parameters.isTimeDependent("alias"));
        CHECK(parameters.isTimeDependent("rate"));
        CHECK(parameters.evaluate("rate", 2.0) == 6.0);
        CHECK(parameters.evaluate("rate", 4.0) == 12.0);
    }
    SECTION("dynamic to static replacement restores static classification") {
        ParameterList dynamicParameters;
        dynamicParameters.add(Parameter("base", Expression::identifier("time")));
        dynamicParameters.add(Parameter("alias", Expression::identifier("base")));
        dynamicParameters.add(Parameter("rate", Expression::identifier("alias")));
        REQUIRE(dynamicParameters.isTimeDependent("rate"));
        dynamicParameters.add(Parameter("base", Expression::number(5.0)));
        dynamicParameters.evaluateAll();
        CHECK_FALSE(dynamicParameters.isTimeDependent("alias"));
        CHECK_FALSE(dynamicParameters.isTimeDependent("rate"));
        CHECK(dynamicParameters.evaluate("rate", 4.0) == 5.0);
    }
}

TEST_CASE("Adding a forward dependency invalidates its cached classification", "[Expression][Parameters]") {
    ParameterList parameters;
    parameters.add(Parameter("alias", Expression::identifier("base")));
    REQUIRE_FALSE(parameters.isTimeDependent("alias"));
    parameters.add(Parameter("base", Expression::identifier("time")));
    CHECK(parameters.isTimeDependent("alias"));
    CHECK(parameters.evaluate("alias", 3.0) == 3.0);
}

TEST_CASE("Declaration changes keep evaluated values readable for export",
          "[Expression][Parameters]") {
    // NetWriter registers derived rate parameters and evaluates them before it
    // writes the NET parameter block, which reads Parameter::getValue()
    // directly. A declaration change must invalidate recomputation without
    // zeroing values that settled consumers still read.
    ParameterList parameters;
    parameters.add(Parameter("base", Expression::number(2.0)));
    parameters.add(Parameter("rate", Expression::binary(
        "*", Expression::identifier("base"), Expression::number(3.0))));
    parameters.evaluateAll();
    REQUIRE(parameters.evaluate("rate") == 6.0);

    // Mirrors appending a derived rate parameter and evaluating it, which
    // dirties the cache the same way the exporter's own evaluation does.
    parameters.add(Parameter("derived", Expression::number(0.5)));
    CHECK(parameters.evaluate("derived") == 0.5);

    CHECK(parameters.get("base").hasValue());
    CHECK(parameters.get("base").getValue() == 2.0);
    CHECK(parameters.get("rate").getValue() == 6.0);
    CHECK(parameters.evaluate("rate") == 6.0);

    // Replacing a dependency still forces its dependents to recompute.
    parameters.add(Parameter("base", Expression::number(5.0)));
    CHECK(parameters.evaluate("rate") == 15.0);
    CHECK(parameters.get("base").getValue() == 5.0);
}

TEST_CASE("Generated parameter graphs preserve mutation semantics", "[Expression][Parameters][Generated]") {
    // Deterministic graph/mutation enumeration makes every failure replayable
    // from Catch's captured depth, declaration order, refresh mode and step.
    struct Mutation { bool timed; double scale; double offset; };
    const std::vector<Mutation> mutations = {
        {false, 0.0, 2.0}, {true, 1.0, 0.0}, {false, 0.0, 5.0},
        {true, 2.0, 1.0}, {false, 0.0, 1.0},
    };
    const auto baseExpression = [](const Mutation& mutation) {
        if (!mutation.timed) return Expression::number(mutation.offset);
        return Expression::binary("+", Expression::binary(
            "*", Expression::identifier("time"), Expression::number(mutation.scale)),
            Expression::number(mutation.offset));
    };
    const auto makeGraph = [&](int depth, bool reversed, const Mutation& mutation) {
        ParameterList parameters;
        for (int position = 0; position <= depth; ++position) {
            const int node = reversed ? depth - position : position;
            auto expression = node == 0 ? baseExpression(mutation) : Expression::binary(
                "+", Expression::binary("*",
                    Expression::identifier("p" + std::to_string(node - 1)),
                    Expression::number(node + 1)), Expression::identifier("p0"));
            parameters.add(Parameter("p" + std::to_string(node), std::move(expression)));
        }
        return parameters;
    };

    for (const int depth : {1, 2, 4, 8}) {
        for (const bool reversed : {false, true}) {
            for (const bool evaluateAll : {false, true}) {
                CAPTURE(depth, reversed, evaluateAll);
                auto reused = makeGraph(depth, reversed, mutations.front());
                (void)reused.evaluate("p" + std::to_string(depth));
                for (std::size_t step = 0; step < mutations.size(); ++step) {
                    const auto& mutation = mutations[step];
                    reused.add(Parameter("p0", baseExpression(mutation)));
                    auto fresh = makeGraph(depth, reversed, mutation);
                    if (evaluateAll) reused.evaluateAll();
                    for (const double time : {0.0, 0.5, 2.0}) {
                        // Independent arithmetic oracle, with no native
                        // expression evaluation or dependency classification.
                        const double base = mutation.scale * time + mutation.offset;
                        double expected = base;
                        for (int node = 0; node <= depth; ++node) {
                            CAPTURE(depth, reversed, evaluateAll, step, time, node);
                            if (node != 0) expected = expected * (node + 1) + base;
                            const auto name = "p" + std::to_string(node);
                            CHECK(reused.isTimeDependent(name) == mutation.timed);
                            CHECK_THAT(reused.evaluate(name, time), Catch::Matchers::WithinAbs(expected, 1e-8));
                            CHECK(reused.evaluate(name, time) == fresh.evaluate(name, time));
                        }
                    }
                }
                // Invalid dependency cycles must report an error and must
                // not poison the next valid mutation of the same graph.
                reused.add(Parameter("p0", Expression::identifier("p" + std::to_string(depth))));
                CHECK_THROWS_WITH(reused.evaluate("p0"),
                    Catch::Matchers::ContainsSubstring("Circular parameter dependency"));
                reused.add(Parameter("p0", baseExpression(mutations.front())));
                auto recovered = makeGraph(depth, reversed, mutations.front());
                CHECK_FALSE(reused.isTimeDependent("p" + std::to_string(depth)));
                CHECK(reused.evaluate("p" + std::to_string(depth)) ==
                      recovered.evaluate("p" + std::to_string(depth)));
            }
        }
    }
}

TEST_CASE("Expression: numeric literals", "[Expression]") {
    auto expr = Expression::number(42.0);
    REQUIRE(expr.evaluate(noResolver) == 42.0);
}

TEST_CASE("Expression numeric rendering preserves round-trip precision", "[Expression]") {
    const auto rendered = Expression::number(3.141592653589793).toString();
    CHECK(rendered == "3.1415926535897931");
}

TEST_CASE("Expression: parameter references", "[Expression]") {
    auto expr = Expression::identifier("k1");
    auto resolver = [](const std::string& name) -> double {
        if (name == "k1") return 3.14;
        return 0.0;
    };
    REQUIRE_THAT(expr.evaluate(resolver), WithinRel(3.14, 1e-10));
}

TEST_CASE("Expression: nested arithmetic", "[Expression]") {
    // (2 + 3) * 4 = 20
    auto sum = Expression::binary("+", Expression::number(2.0), Expression::number(3.0));
    auto expr = Expression::binary("*", std::move(sum), Expression::number(4.0));
    REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(20.0, 1e-10));
}

TEST_CASE("Expression partial evaluation folds constants and preserves symbols",
          "[Expression][PartialEvaluation]") {
    const auto simplify = [](const std::string& source) {
        return partialEvaluate(bng::parser::parseExpression(source));
    };

    CHECK(simplify("if(1>0,k1,k2)").toString() == "k1");
    CHECK(simplify("if(2*3==6,k1+0,k2)").toString() == "k1");
    CHECK(simplify("if(!0 && 4>2,k1,k2)").toString() == "k1");

    const auto symbolic = simplify("if(kConstant>0,k1,k2)");
    CHECK(symbolic.kind() == ExpressionKind::Function);
    CHECK(symbolic.name() == "if");
    CHECK(symbolic.toString() == "if((kConstant > 0), k1, k2)");
}

TEST_CASE("Expression partial evaluation does not inspect an unreachable branch",
          "[Expression][PartialEvaluation]") {
    const auto expression = bng::parser::parseExpression("if(1,7,1/0)");
    CHECK(partialEvaluate(expression).toString() == "7");
}

TEST_CASE("Expression partial evaluation preserves scoped observable references",
          "[Expression][PartialEvaluation]") {
    const auto expression = Expression::function(
        "if", {Expression::observableRef("C_local", {Expression::identifier("x")}),
               Expression::binary("+", Expression::identifier("k1"),
                                  Expression::number(0.0)),
               Expression::number(0.0)});

    CHECK(partialEvaluate(expression).toString() ==
          "if(C_local(x), k1, 0)");
}

TEST_CASE("Expression partial evaluation follows nested zero-argument functions",
          "[Expression][PartialEvaluation]") {
    const Function choose("choose", {},
                          bng::parser::parseExpression("if(2*3==6,k1+0,k2)"));
    const Function wrapper("wrapper", {},
                           bng::parser::parseExpression("choose()"));
    const std::vector<Function> functions{choose, wrapper};

    const auto expression = bng::parser::parseExpression("wrapper()");
    CHECK(partialEvaluate(expression, functions).toString() == "k1");
}

TEST_CASE("Expression partial evaluation folds numeric user-function arguments",
          "[Expression][PartialEvaluation]") {
    const Function rateAdjust(
        "rate_adjust", {"k"},
        Expression::binary("*", Expression::identifier("k"),
                           Expression::number(2.0)));
    const std::vector<Function> functions{rateAdjust};
    const auto expression = Expression::function(
        "rate_adjust", {Expression::binary("+", Expression::number(2.0),
                                            Expression::number(3.0))});

    CHECK(partialEvaluate(expression, functions).toString() == "10");
}

TEST_CASE("Expression partial evaluation preserves dynamic function dependencies",
          "[Expression][PartialEvaluation]") {
    const Function base("base", {},
                        bng::parser::parseExpression("k + atotal()"));
    const Function rate("rate", {},
                        bng::parser::parseExpression("base() + 1"));
    const std::vector<Function> functions{base, rate};

    CHECK(partialEvaluate(bng::parser::parseExpression("rate()"), functions)
              .toString() == "rate()");
}

TEST_CASE("Expression partial evaluation preserves dynamic functions with arguments",
          "[Expression][PartialEvaluation]") {
    const Function base("base", {},
                        Expression::binary(
                            "+", Expression::identifier("k"),
                            Expression::function("atotal", {})));
    const Function rateAdjust(
        "rate_adjust", {"k"},
        Expression::binary(
            "+", Expression::binary("*", Expression::identifier("k"),
                                    Expression::number(2.0)),
            Expression::function("base", {})));
    const std::vector<Function> functions{base, rateAdjust};
    const auto expression =
        Expression::function("rate_adjust", {Expression::identifier("k1")});

    CHECK(partialEvaluate(expression, functions).toString() ==
          "rate_adjust(k1)");
}

TEST_CASE("Expression partial evaluation preserves dynamic scoped functions",
          "[Expression][PartialEvaluation]") {
    const Function methLevel(
        "MethLevel", {"x"},
        bng::parser::parseExpression("1*R1(x)+2*R2(x)"));
    const Function constantBranch(
        "ConstantBranch", {"x"},
        bng::parser::parseExpression("if(1,7,R1(x))"));
    const std::vector<Function> functions{methLevel, constantBranch};
    const auto expression = bng::parser::parseExpression("MethLevel(y)");

    CHECK(partialEvaluate(expression, functions).toString() == "MethLevel(y)");
    CHECK(partialEvaluate(bng::parser::parseExpression("ConstantBranch(y)"),
                          functions).toString() == "7");
}

TEST_CASE("Expression: power operator", "[Expression]") {
    auto expr = Expression::binary("^", Expression::number(2.0), Expression::number(10.0));
    REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(1024.0, 1e-10));
}

TEST_CASE("Legacy expression operators remain accepted", "[Expression][issue-54]") {
    const auto evaluate = [](const std::string& source) {
        return bng::parser::parseExpression(source).evaluate(noResolver);
    };

    CHECK(evaluate("2**3") == 8.0);
    CHECK(evaluate("1~=2") == 1.0);
    CHECK(evaluate("!0") == 1.0);
    CHECK(evaluate("~1") == 0.0);
}

TEST_CASE(
    "Standalone expression parsing rejects lexer errors and trailing tokens",
    "[Expression]") {
    CHECK_THROWS(bng::parser::parseExpression("2^3 trailing"));
    CHECK_THROWS(bng::parser::parseExpression("2`^3"));

    const auto ordinary = bng::parser::parseExpression("2^3 + 1");
    CHECK(ordinary.evaluate(noResolver) == 9.0);

    const auto table = bng::parser::parseExpression("TFUN([0, 1], [2, 4], time)");
    CHECK(table.kind() == ExpressionKind::TableFunction);
}

TEST_CASE("Expression: built-in functions", "[Expression]") {
    SECTION("sin") {
        auto expr = Expression::function("sin", {Expression::number(0.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(0.0, 1e-10));
    }
    SECTION("cos") {
        auto expr = Expression::function("cos", {Expression::number(0.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(1.0, 1e-10));
    }
    SECTION("exp") {
        auto expr = Expression::function("exp", {Expression::number(0.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(1.0, 1e-10));
    }
    SECTION("log/ln") {
        auto expr = Expression::function("ln", {Expression::number(1.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(0.0, 1e-10));
    }
    SECTION("sqrt") {
        auto expr = Expression::function("sqrt", {Expression::number(9.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(3.0, 1e-10));
    }
    SECTION("abs") {
        auto expr = Expression::function("abs", {Expression::number(-5.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(5.0, 1e-10));
    }
    SECTION("factorial") {
        auto expr = Expression::function("factorial", {Expression::number(5.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(120.0, 1e-10));
    }
    SECTION("min") {
        auto expr = Expression::function("min", {Expression::number(3.0), Expression::number(7.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(3.0, 1e-10));
    }
    SECTION("max") {
        auto expr = Expression::function("max", {Expression::number(3.0), Expression::number(7.0)});
        REQUIRE_THAT(expr.evaluate(noResolver), WithinRel(7.0, 1e-10));
    }
    SECTION("if") {
        auto exprTrue = Expression::function("if", {Expression::number(1.0), Expression::number(10.0), Expression::number(20.0)});
        REQUIRE_THAT(exprTrue.evaluate(noResolver), WithinRel(10.0, 1e-10));
        auto exprFalse = Expression::function("if", {Expression::number(0.0), Expression::number(10.0), Expression::number(20.0)});
        REQUIRE_THAT(exprFalse.evaluate(noResolver), WithinRel(20.0, 1e-10));
    }
}

TEST_CASE("Expression: factorial rejects non-integer and overflowing domains", "[Expression]") {
    CHECK_THROWS_WITH(
        Expression::function("factorial", {Expression::number(-1.0)}).evaluate(noResolver),
        "Function 'factorial' expects a non-negative integer");
    CHECK_THROWS_WITH(
        Expression::function("factorial", {Expression::number(2.5)}).evaluate(noResolver),
        "Function 'factorial' expects a non-negative integer");
    CHECK_THROWS_WITH(
        Expression::function("factorial", {Expression::number(171.0)}).evaluate(noResolver),
        "Function 'factorial' overflows double precision");
}

TEST_CASE("Expression: TFUN resolution via resolver", "[Expression]") {
    auto expr = Expression::function("TFUN", {Expression::identifier("myTfun")});
    auto resolver = [](const std::string& name) -> double {
        if (name == "__tfun_myTfun__") return 42.5;
        return 0.0;
    };
    REQUIRE_THAT(expr.evaluate(resolver, 5.0), WithinRel(42.5, 1e-10));
}

TEST_CASE("Expression: evaluateLocal with context overrides", "[Expression]") {
    auto expr = Expression::binary("+", Expression::identifier("x"), Expression::identifier("k"));
    auto globalResolver = [](const std::string& name) -> double {
        if (name == "k") return 10.0;
        return 0.0;
    };
    std::unordered_map<std::string, double> local = {{"x", 5.0}};
    REQUIRE_THAT(expr.evaluateLocal(globalResolver, local), WithinRel(15.0, 1e-10));
}

TEST_CASE("Expression: checkLocalDependency", "[Expression]") {
    auto expr = Expression::binary("*", Expression::identifier("x"), Expression::identifier("k"));
    std::set<std::string> localNames = {"x"};
    REQUIRE(expr.checkLocalDependency(localNames) == true);

    std::set<std::string> otherNames = {"y", "z"};
    REQUIRE(expr.checkLocalDependency(otherNames) == false);
}

TEST_CASE("Expression: getDependencies completeness", "[Expression]") {
    auto expr = Expression::binary("+",
        Expression::binary("*", Expression::identifier("a"), Expression::identifier("b")),
        Expression::function("sin", {Expression::identifier("c")})
    );
    auto deps = expr.getDependencies();
    REQUIRE(deps.count("a") == 1);
    REQUIRE(deps.count("b") == 1);
    REQUIRE(deps.count("c") == 1);
    REQUIRE(deps.size() == 3);
}

TEST_CASE("Expression: time alias 't'", "[Expression]") {
    auto expr = Expression::identifier("t");
    auto resolver = [](const std::string& name) -> double {
        if (name == "time") return 99.0;
        throw std::runtime_error("Unknown: " + name);
    };
    // 't' should be recognized as time alias
    auto deps = expr.getDependencies();
    REQUIRE(deps.empty());
}

TEST_CASE("ExpressionEval facade binds time and symbols", "[ExpressionEval]") {
    auto expr = Expression::binary(
        "+", Expression::identifier("k"),
        Expression::function("sin", {Expression::identifier("time")}));
    const std::unordered_map<std::string, double> symbols = {{"k", 2.0}};

    REQUIRE_THAT(bng::eval::evaluate(expr, 0.0, symbols), WithinRel(2.0, 1e-10));
    REQUIRE_THAT(bng::eval::evaluate(expr, 1.0, symbols),
                 WithinRel(2.8414709848, 1e-10));
}

TEST_CASE("ExpressionEval facade reports missing symbols", "[ExpressionEval]") {
    const auto expr = Expression::identifier("missing");
    CHECK_THROWS_WITH(
        bng::eval::evaluate(expr, 0.0, {}),
        "Unknown expression symbol 'missing'");
    CHECK_THROWS_WITH(
        bng::eval::evaluate(expr, bng::eval::Context {}),
        "Expression evaluation requires a symbol resolver");
}

// ---------------------------------------------------------------------------
// Convergence regressions: the shared builtin table and the two engines that
// consume it. Each case below is a behavior that previously differed between
// bng::ast::Expression (ODE RHS / SSA propensity) and the NFsim ExprTk path.
// ---------------------------------------------------------------------------

TEST_CASE("Expression: rint matches the BNG2 oracle at half-integers",
          "[Expression][builtins]") {
    // Oracle: legacy/perl/Perl2/Expression.pm:74
    //   "rint" => { FPTR => sub { floor( $_[0] + 0.5 ) }, NARGS => 1 }
    //
    // This used to be std::rint here (round-half-to-EVEN) and std::round in
    // cpp/nfsim/NFfunction/nfsim_funcparser.h (round-half-AWAY-from-zero), so
    // the two engines disagreed with each other and each disagreed with BNG2
    // at different inputs. Verified against `perl -e 'use POSIX qw/floor/;
    // print floor($x+0.5)'` for every value below.
    struct Case { double input; double expected; };
    const Case cases[] = {
        {-2.5, -2.0},  // std::round gave -3
        {-1.5, -1.0},  // std::rint gave -2, std::round gave -2
        {-0.5,  0.0},  // std::rint gave -0, std::round gave -1
        { 0.5,  1.0},  // std::rint gave 0
        { 1.5,  2.0},  // both engines already agreed
        { 2.5,  3.0},  // std::rint gave 2
        { 3.5,  4.0},
    };
    for (const auto& c : cases) {
        const auto expr = Expression::function("rint", {Expression::number(c.input)});
        CHECK_THAT(expr.evaluate(noResolver), WithinRel(c.expected, 1e-12));
    }
}

TEST_CASE("Expression: sign is implemented in the shared evaluator",
          "[Expression][builtins]") {
    // sign() was accepted by the direct-NFsim gate and registered in the
    // ExprTk shim, but had no implementation here, so it evaluated under
    // NFsim and fell through to the user-function resolver under ODE/SSA.
    // Definition matches detail::SignFunction in nfsim_funcparser.h.
    CHECK_THAT(Expression::function("sign", {Expression::number(3.5)})
                   .evaluate(noResolver), WithinRel(1.0, 1e-12));
    CHECK_THAT(Expression::function("sign", {Expression::number(-3.5)})
                   .evaluate(noResolver), WithinRel(-1.0, 1e-12));
    CHECK(Expression::function("sign", {Expression::number(0.0)})
              .evaluate(noResolver) == 0.0);
}

TEST_CASE("Expression: 'log' is rejected with the three explicit spellings",
          "[Expression][builtins]") {
    // BNGL has no bare `log`; the BNG2 table exposes ln, log10, and log2
    // only (Expression.pm:56). ExprTk's `log` is natural, so admitting the
    // name meant a model written expecting base 10 silently got base e.
    // It must not reach the user-function resolver either.
    const auto expr = Expression::function("log", {Expression::number(100.0)});
    CHECK_THROWS_WITH(expr.evaluate(noResolver),
                      Catch::Matchers::ContainsSubstring("ln") &&
                      Catch::Matchers::ContainsSubstring("log10") &&
                      Catch::Matchers::ContainsSubstring("log2"));

    // The three supported spellings each keep their own base.
    CHECK_THAT(Expression::function("ln", {Expression::number(std::exp(1.0))})
                   .evaluate(noResolver), WithinRel(1.0, 1e-10));
    CHECK_THAT(Expression::function("log10", {Expression::number(100.0)})
                   .evaluate(noResolver), WithinRel(2.0, 1e-10));
    CHECK_THAT(Expression::function("log2", {Expression::number(8.0)})
                   .evaluate(noResolver), WithinRel(3.0, 1e-10));
}

TEST_CASE("Builtin table: the two engines agree", "[builtins]") {
    using namespace bng::ast::builtins;

    // The invariant that matters. Before the table existed, the NFsim gate and
    // the shared evaluator kept independent lists and drifted: `sign` and
    // `log` were NFsim-only. If someone teaches one engine a new name, this
    // fails until the other learns it too.
    for (const auto& builtin : kBuiltins) {
        if (builtin.nfsim != NfsimBackend::Unavailable) {
            INFO("NFsim-evaluable builtin missing from the shared evaluator: "
                 << builtin.name);
            CHECK(builtin.sharedEvaluator);
        }
    }

    CHECK_FALSE(isBuiltin("log"));
    CHECK(isNfsimEvaluable("avg"));   // BNG2 builtin, was forcing an XML fallback
    CHECK(isNfsimEvaluable("sign"));

    // Case-SENSITIVE: the shim is compiled with
    // exprtk_disable_caseinsensitivity, so SIN(x) used to pass the gate and
    // then fail inside GlobalFunction::prepareForSimulation().
    CHECK(isNfsimEvaluable("sin"));
    CHECK_FALSE(isNfsimEvaluable("SIN"));

    // Rate-law and table constructs have dedicated lowering and must never be
    // admitted by a generic function gate.
    for (const char* name : {"Sat", "MM", "Hill", "Arrhenius",
                             "FunctionProduct", "TFUN", "tfun"}) {
        INFO("rate-law construct leaked into the generic builtin gate: " << name);
        CHECK_FALSE(isNfsimEvaluable(name));
    }
    // mratio and factorial are supported by both the shared evaluator and NFsim
    // (which delegates to the shared evaluator via nfsim_funcparser.h).
    CHECK(isNfsimEvaluable("mratio"));
    CHECK(isNfsimEvaluable("factorial"));
    CHECK(acceptsArgumentCount("mratio", 3));
    CHECK(acceptsArgumentCount("factorial", 1));

    CHECK(acceptsArgumentCount("if", 3));
    CHECK_FALSE(acceptsArgumentCount("if", 2));
    CHECK(acceptsArgumentCount("min", 4));       // variadic
    CHECK_FALSE(acceptsArgumentCount("min", 0));
    CHECK(acceptsArgumentCount("sqrt", 1));
    CHECK_FALSE(acceptsArgumentCount("sqrt", 2));
}

TEST_CASE("mratio evaluates Gauss continued fraction accurately for large negative arguments",
          "[Expression][mratio]") {
    const auto evaluate = [](const std::string& source) {
        return bng::parser::parseExpression(source).evaluate(noResolver);
    };

    // Large negative parameters from the canonical BNG2 dimer equilibrium model
    // (a = -1000, b = 9001, z = -10000); series expansion overflows to NaN.
    const double u1 = (-1.0 / 9001.0) * evaluate("mratio(-1000, 9001, -10000)");
    const double u2 = (-1.0 / 9002.0) * evaluate("mratio(-999, 9002, -10000)");
    const double cMean = 1000.0 * (1.0 + 10000.0 * u1);
    const double cSdev = std::sqrt(
        (-1000.0) * (-999.0) * 1.0e8 * u2 * u1 -
        (-1000.0) * (-10000.0) * u1 * (1.0 + (-1000.0) * (-10000.0) * u1));

    CHECK(std::isfinite(u1));
    CHECK(std::isfinite(u2));
    CHECK_THAT(cMean, WithinRel(487.5199603907, 1e-10));
    CHECK_THAT(cMean + 2.0 * cSdev, WithinRel(518.7261409425, 1e-10));
    CHECK_THAT(cMean - 2.0 * cSdev, WithinRel(456.3137798390, 1e-10));

    // Boundary cases: z = 0 and a = b both give M(a+1, b+1, z) / M(a, b, z) == 1.
    CHECK_THAT(evaluate("mratio(2.5, 4.0, 0.0)"), WithinRel(1.0, 1e-12));
    CHECK_THAT(evaluate("mratio(3.0, 3.0, -5.0)"), WithinRel(1.0, 1e-12));
    CHECK(std::isnan(evaluate("mratio(1.0, 0.0, 1.0)")));
}

TEST_CASE("Builtin _pi() and _e() zero-arg calls parse and evaluate identically to constants",
          "[Expression][builtins]") {
    const auto evaluate = [](const std::string& source) {
        return bng::parser::parseExpression(source).evaluate(noResolver);
    };

    CHECK_THAT(evaluate("_pi()"), WithinRel(std::acos(-1.0), 1e-14));
    CHECK_THAT(evaluate("_e()"), WithinRel(std::exp(1.0), 1e-14));
    CHECK_THAT(evaluate("_pi"), WithinRel(std::acos(-1.0), 1e-14));
    CHECK_THAT(evaluate("_e"), WithinRel(std::exp(1.0), 1e-14));
    CHECK_THROWS(evaluate("_pi(1)"));
    CHECK_THROWS(evaluate("_e(1)"));

    auto model = bng::parser::parseModel(R"BNG(
begin model
begin parameters
  p1 _pi()
  p2 _e()
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  f1() = _pi() + _e()
end functions
begin reaction rules
  0 -> A() _pi() + _e()
end reaction rules
end model
)BNG");
    REQUIRE(model != nullptr);
    model->getParameters().evaluateAll();
    CHECK_THAT(model->getParameters().evaluate("p1"), WithinRel(std::acos(-1.0), 1e-14));
    CHECK_THAT(model->getParameters().evaluate("p2"), WithinRel(std::exp(1.0), 1e-14));
}

TEST_CASE("Negative power operands are parenthesized when serialized") {
    const auto negNumPow = bng::parser::parseExpression("-2^k");
    const auto parenNegPow = bng::parser::parseExpression("(-2)^k");
    const auto negVarPow = bng::parser::parseExpression("-k^2");
    const auto subPow = bng::parser::parseExpression("0-2^k");

    CHECK(negNumPow.toString() == "((-2) ^ k)");
    CHECK(parenNegPow.toString() == "((-2) ^ k)");
    CHECK(negVarPow.toString() == "((-k) ^ 2)");
    CHECK(subPow.toString() == "(0 - (2 ^ k))");

    const auto resolve = [](const std::string& name) -> double {
        if (name == "k") return 2.0;
        throw std::runtime_error("unexpected " + name);
    };
    using Catch::Matchers::WithinAbs;
    CHECK_THAT(negNumPow.evaluate(resolve), WithinAbs(4.0, 1e-12));
    CHECK_THAT(parenNegPow.evaluate(resolve), WithinAbs(4.0, 1e-12));
    CHECK_THAT(negVarPow.evaluate(resolve), WithinAbs(4.0, 1e-12));
    CHECK_THAT(subPow.evaluate(resolve), WithinAbs(-4.0, 1e-12));

    // Round-tripping the serialized form preserves the same value.
    CHECK_THAT(bng::parser::parseExpression(negNumPow.toString()).evaluate(resolve), WithinAbs(4.0, 1e-12));
    CHECK_THAT(bng::parser::parseExpression(subPow.toString()).evaluate(resolve), WithinAbs(-4.0, 1e-12));

    // Folded negative number as power base is also parenthesized.
    const auto folded = Expression::binary("^", Expression::number(-2.0), Expression::identifier("k"));
    CHECK(folded.toString() == "((-2) ^ k)");
}

TEST_CASE("if() treats any nonzero numeric condition as true") {
    using Catch::Matchers::WithinAbs;
    const auto resolve = [](const std::string& name) -> double {
        if (name == "kD") return 0.7;
        if (name == "kA") return 2.0;
        if (name == "kB") return 3.0;
        throw std::runtime_error("unexpected " + name);
    };
    CHECK_THAT(bng::parser::parseExpression("if(kD-0.5, kA, kB)").evaluate(resolve), WithinAbs(2.0, 1e-12));
    CHECK_THAT(bng::parser::parseExpression("if(0.5-kD-0.8, kA, kB)").evaluate(resolve), WithinAbs(2.0, 1e-12));
    CHECK_THAT(bng::parser::parseExpression("if(kD-0.2, kA, kB)").evaluate(resolve), WithinAbs(2.0, 1e-12));
    CHECK_THAT(bng::parser::parseExpression("if(kD-0.7, kA, kB)").evaluate(resolve), WithinAbs(3.0, 1e-12));
    CHECK_THAT(bng::parser::parseExpression("if(kD-0.5 > 0, kA, kB)").evaluate(resolve), WithinAbs(2.0, 1e-12));
}

TEST_CASE("quotient, rem, piecewise_undefined, Sat, and MM4 preserve exact boundaries and scale invariance",
          "[Expression][builtins][followup]") {
    const auto evaluate = [](const std::string& source) {
        return bng::parser::parseExpression(source).evaluate(noResolver);
    };

    // FU-02: exact truncating quotient and remainder
    CHECK(evaluate("rem(10000000000000000, 3)") == 1.0);
    CHECK(evaluate("rem(-10000000000000000, 3)") == -1.0);
    CHECK(evaluate("rem(10000000000000000, -3)") == 1.0);
    CHECK(std::isnan(evaluate("rem(5, 0)")));
    CHECK(evaluate("quotient(18000000000000002, 3)") == 6000000000000000.0);
    CHECK(evaluate("quotient(-18000000000000002, 3)") == -6000000000000000.0);
    CHECK(evaluate("quotient(18000000000000002, -3)") == -6000000000000000.0);
    CHECK(evaluate("quotient(18000000000000004, 3)") == 6000000000000001.0);
    // Above 2^53, the exact truncated integer can be a midpoint. Ties
    // must round to even, whether that is above or below the midpoint.
    CHECK(evaluate("quotient(72057594037927616, 5)") == 14411518807585524.0);
    CHECK(evaluate("quotient(72057594037917968, 3)") == 24019198012639320.0);
    CHECK(evaluate("quotient(-72057594037917968, 3)") == -24019198012639320.0);
    CHECK(evaluate("quotient(72057594037927616, -5)") == -14411518807585524.0);
    CHECK(evaluate("quotient(-7.5, 2)") == -3.0);
    CHECK(evaluate("quotient(7.5, -2)") == -3.0);
    CHECK(std::isnan(evaluate("quotient(5, 0)")));

    // FU-03: lazy piecewise_undefined throws only when reached
    CHECK(evaluate("if(1, 42, piecewise_undefined())") == 42.0);
    CHECK_THROWS_AS(evaluate("if(0, 42, piecewise_undefined())"), std::runtime_error);

    // FU-04: scale-invariant 4-arg Michaelis-Menten
    const double golden = (3.0 - std::sqrt(5.0)) / 2.0;
    CHECK_THAT(evaluate("MM(1, 1, 1, 1)"), WithinRel(golden, 1e-12));
    CHECK_THAT(evaluate("MM(1e200, 1e-200, 1e-200, 1e-200)"), WithinRel(golden, 1e-12));
    CHECK_THAT(evaluate("MM(1e300, 1e-300, 1e-300, 1e-300)"), WithinRel(golden, 1e-12));
    CHECK_THAT(evaluate("MM(1e300, 1e100, 1e-100, 1e-100)"), WithinRel(1.0, 1e-12));
    CHECK_THAT(evaluate("MM(1e200, 0, 2e-200, 5e-200)"), WithinRel(2.0, 1e-12));
    CHECK(evaluate("MM(1e200, 1e-200, 0, 1e-200)") == 0.0);

    // FU-05: overflow- and underflow-safe Saturation
    CHECK_THAT(evaluate("1e200 * Sat(1e-200, 1e-200, 1e-200)"), WithinRel(0.5, 1e-12));
    CHECK_THAT(evaluate("1e300 * Sat(1e-300, 1e-300, 1e-300)"), WithinRel(0.5, 1e-12));
    CHECK_THAT(evaluate("Sat(1.0, 1e308, 1e308)"), WithinRel(0.5, 1e-12));
    CHECK_THAT(evaluate("Sat(1e250, 1e150, 1e-200) * 1e100"), WithinRel(1.0, 1e-12));
    CHECK(evaluate("Sat(5.0, 1.0, 0.0)") == 0.0);
}

TEST_CASE("Expression handles sign(NaN), -0.0 parenthesization, user sign() partialEvaluate, and _pi/_e parameter fallback",
          "[Expression][builtins][Parameters]") {
    // 1. sign(NaN) must return NaN, not 0.0
    const double nanVal = std::numeric_limits<double>::quiet_NaN();
    CHECK(std::isnan(Expression::function("sign", {Expression::number(nanVal)}).evaluate(noResolver)));

    // 2. User-defined function shadowing a Bng3Extension builtin (ObservableRef) expands in partialEvaluate
    const Function userSign(
        "sign", {"x"},
        Expression::binary("+", Expression::identifier("x"), Expression::number(10.0)));
    const std::vector<Function> fns{userSign};
    const auto callRef = Expression::observableRef("sign", {Expression::number(2.0)});
    CHECK(partialEvaluate(callRef, fns).toString() == "12");

    // 3. Negative zero -0.0 renders with parentheses in Unary and Binary("^", ...)
    const double negZero = -0.0;
    const auto unaryNegZero = Expression::unary("-", Expression::number(negZero));
    CHECK(unaryNegZero.toString().rfind("--", 0) != 0);
    CHECK(unaryNegZero.toString().find("-(") == 0);
    const auto powNegZero = Expression::binary("^", Expression::number(negZero), Expression::identifier("k"));
    CHECK(powNegZero.toString().find("((-") == 0);

    // 4. ParameterList resolves _pi / _PI / _e fallback unless overridden
    ParameterList params;
    params.add(Parameter("area", Expression::binary("*", Expression::identifier("_pi"), Expression::number(4.0))));
    params.add(Parameter("euler", Expression::identifier("_e")));
    params.evaluateAll();
    CHECK_THAT(params.evaluate("area"), WithinRel(4.0 * 3.14159265358979323846, 1e-12));
    CHECK_THAT(params.evaluate("euler"), WithinRel(2.71828182845904523536, 1e-12));
}

TEST_CASE("ExpressionBuiltins: negative-Kh Hill overflow/underflow and +inf Km MM4",
          "[Expression][builtins][MathAuditRound4]") {
    const double inf = std::numeric_limits<double>::infinity();
    // Negative Kh with even integer exponent avoids S^n / Kh^n overflow and underflow
    CHECK_THAT(bng::ast::builtins::evaluateHillRate(5.0, -2.0, 2.0, 1e200), WithinRel(5.0, 1e-12));
    CHECK_THAT(bng::ast::builtins::evaluateHillRate(5.0, -1e200, 2.0, 1e200), WithinRel(2.5, 1e-12));
    CHECK_THAT(bng::ast::builtins::evaluateHillRate(5.0, -1e-200, 2.0, 1e-200), WithinRel(2.5, 1e-12));
    // Negative Kh with odd integer exponent: S^3 / (S^3 - |Kh|^3)
    CHECK_THAT(bng::ast::builtins::evaluateHillRate(5.0, -2.0, 3.0, 1e200), WithinRel(5.0, 1e-12));
    CHECK_THAT(bng::ast::builtins::evaluateHillRate(7.0, -2.0, 3.0, 4.0), WithinRel(8.0, 1e-12));
    CHECK(bng::ast::builtins::evaluateHillRate(5.0, -2.0, 3.0, 2.0) == 0.0);
    // Negative Kh with non-integer exponent stays NaN
    CHECK(std::isnan(bng::ast::builtins::evaluateHillRate(5.0, -2.0, 2.5, 4.0)));
    // MM4 with Km = +inf and finite positive inputs evaluates to 0.0, not NaN
    CHECK(bng::ast::builtins::evaluateMichaelisMenten4(3.0, inf, 10.0, 5.0) == 0.0);
    CHECK(std::isnan(bng::ast::builtins::evaluateMichaelisMenten4(inf, inf, 10.0, 5.0)));
    // MM4 with St = +inf or Et = +inf and finite positive Km evaluates to kcat * min(St, Et)
    CHECK_THAT(bng::ast::builtins::evaluateMichaelisMenten4(3.0, 2.0, inf, 5.0), WithinRel(15.0, 1e-12));
    CHECK_THAT(bng::ast::builtins::evaluateMichaelisMenten4(3.0, 2.0, 10.0, inf), WithinRel(30.0, 1e-12));
    CHECK(std::isinf(bng::ast::builtins::evaluateMichaelisMenten4(3.0, 2.0, inf, inf)));
}

TEST_CASE("ExpressionBuiltins: exact round-half-up rint without IEEE-754 double rounding",
          "[Expression][builtins][MathAuditRound16]") {
    const double halfMinusUlp = std::nextafter(0.5, 0.0);
    const double oddBig = static_cast<double>((std::uint64_t{1} << 52) + 1);
    const double negOddBig = -oddBig;
    const double nanVal = std::numeric_limits<double>::quiet_NaN();
    const double infVal = std::numeric_limits<double>::infinity();

    CHECK(bng::ast::builtins::evaluateRintHalfUp(halfMinusUlp) == 0.0);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(oddBig) == oddBig);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(negOddBig) == negOddBig);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(2.5) == 3.0);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(-1.5) == -1.0);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(-0.5) == 0.0);
    CHECK(std::isnan(bng::ast::builtins::evaluateRintHalfUp(nanVal)));
    CHECK(bng::ast::builtins::evaluateRintHalfUp(infVal) == infVal);
    CHECK(bng::ast::builtins::evaluateRintHalfUp(-infVal) == -infVal);

    CHECK(Expression::function("rint", {Expression::number(halfMinusUlp)}).evaluate(noResolver) == 0.0);
    CHECK(Expression::function("rint", {Expression::number(oddBig)}).evaluate(noResolver) == oddBig);
}

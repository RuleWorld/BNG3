#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "actions/ActionDispatch.hpp"
#include "actions/InMemoryActionExecutor.hpp"
#include "parser/BNGAstVisitor.hpp"

using namespace bng;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;

namespace {

std::unique_ptr<ast::Model> parseModel(const std::string& source) {
    auto model = parser::parseModel(source);
    REQUIRE(model != nullptr);
    return model;
}

} // namespace

TEST_CASE("InMemoryActionExecutor runs parameter/concentration protocol with suffix propagation",
          "[in_memory_action_executor]") {
    auto model = parseModel(R"BNGL(
begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 90
  B() 0
end seed species
begin observables
  Molecules nA A()
  Molecules nB B()
end observables
begin reaction rules
  A() -> B() k1
end reaction rules
end model

begin actions
  generate_network({overwrite=>1})
  saveParameters("p_init")
  setParameter("k1", 2.0)
  saveConcentrations("c_init")
  setConcentration("A()", 120)
  simulate({method=>"ssa", t_end=>1.0, n_steps=>4, seed=>17, suffix=>"p1"})
  resetParameters("p_init")
  simulate({method=>"ode", t_end=>2.0, n_steps=>4, continue=>1, suffix=>"p2"})
  resetConcentrations("c_init")
  simulate({method=>"ode", t_end=>3.0, n_steps=>4, continue=>1, suffix=>"p3"})
end actions
)BNGL");

    actions::InMemoryActionExecutor executor(*model);
    actions::InMemoryExecutionOptions opts;
    opts.failClosedOnHostFs = true;

    const auto result = executor.executeActions(opts);
    REQUIRE(result.ok);
    REQUIRE(result.yieldStatus == actions::ActionYieldStatus::Completed);
    REQUIRE(!result.truncated);
    REQUIRE(result.phasesRequested == 3);
    REQUIRE(result.phasesExecuted == 3);
    REQUIRE(result.phases.size() == 3);

    CHECK(result.phases[0].suffix == "p1");
    CHECK(result.phases[1].suffix == "p2");
    CHECK(result.phases[2].suffix == "p3");

    // Phase 1 starts with overridden A()=120.
    REQUIRE(!result.phases[0].odeResult.observables.empty());
    CHECK_THAT(result.phases[0].odeResult.observables.front()[0], WithinAbs(120.0, 1e-12));
    CHECK_THAT(result.phases[0].odeResult.timePoints.back(), WithinAbs(1.0, 1e-12));

    // Phase 2 continues smoothly from Phase 1 terminal state with k1=1.0.
    const double p1EndA = result.phases[0].odeResult.observables.back()[0];
    const double p1EndB = result.phases[0].odeResult.observables.back()[1];
    CHECK_THAT(p1EndA + p1EndB, WithinAbs(120.0, 1e-9));
    CHECK_THAT(result.phases[1].odeResult.observables.front()[0], WithinAbs(p1EndA, 1e-9));
    CHECK_THAT(result.phases[1].odeResult.observables.back()[0],
               WithinAbs(p1EndA * std::exp(-1.0), 1e-6));

    // Phase 3 runs after resetConcentrations("c_init"), restoring total A+B=90.
    REQUIRE(!result.phases[2].odeResult.observables.empty());
    const double p3StartTotal =
        result.phases[2].odeResult.observables.front()[0] +
        result.phases[2].odeResult.observables.front()[1];
    CHECK_THAT(p3StartTotal, WithinAbs(90.0, 1e-9));
    CHECK_THAT(result.phases[2].odeResult.timePoints.back(), WithinAbs(3.0, 1e-12));
}

TEST_CASE("InMemoryActionExecutor enforces PR #300 SSA maxEvents truncation and halts later phases",
          "[in_memory_action_executor]") {
    const std::string modelPrefix = R"BNGL(
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules nA A()
  Molecules nB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
)BNGL";

    {
        auto cappedModel = parseModel(modelPrefix + R"BNGL(
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa", t_end=>2.0, n_steps=>4, seed=>11, max_events=>5, suffix=>"cap_p1"})
  simulate({method=>"ode", t_end=>4.0, n_steps=>4, continue=>1, suffix=>"cap_p2"})
end actions
)BNGL");
        actions::InMemoryActionExecutor executor(*cappedModel);
        actions::InMemoryExecutionOptions opts;
        opts.recordFirings = true;
        const auto result = executor.executeActions(opts);

        REQUIRE(result.ok);
        REQUIRE(result.truncated);
        CHECK(result.truncationReason == "maxEvents");
        REQUIRE(result.phasesRequested == 2);
        REQUIRE(result.phasesExecuted == 1);
        REQUIRE(result.phases.size() == 1);
        CHECK(result.phases[0].suffix == "cap_p1");

        REQUIRE(result.lastValidTime.has_value());
        CHECK(*result.lastValidTime > 0.0);
        // Sample grid is 0, 0.5, 1.0, 1.5, 2.0 -> 5 firings happen before 0.5,
        // and there must be NO padded rows at 0.5..2.0.
        CHECK(*result.lastValidTime < 0.5);
        REQUIRE(result.phases[0].odeResult.timePoints.size() == 2);
        CHECK_THAT(result.phases[0].odeResult.timePoints.back(),
                   WithinAbs(*result.lastValidTime, 1e-12));
        CHECK_THAT(result.phases[0].odeResult.observables.back()[0], WithinAbs(95.0, 1e-12));
        CHECK_THAT(result.phases[0].odeResult.observables.back()[1], WithinAbs(5.0, 1e-12));

        // Firing log captured exactly 5 firings ending at last_valid_time.
        REQUIRE(result.firingLog.size() == 5);
        CHECK_THAT(result.firingLog.back().time, WithinAbs(*result.lastValidTime, 1e-12));
        for (std::size_t i = 1; i < result.firingLog.size(); ++i) {
            CHECK(result.firingLog[i].time >= result.firingLog[i - 1].time);
            CHECK(!result.firingLog[i].reactionLabel.empty());
        }
    }

    {
        auto uncappedModel = parseModel(modelPrefix + R"BNGL(
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa", t_end=>2.0, n_steps=>4, seed=>11, suffix=>"uncap_p1"})
  simulate({method=>"ode", t_end=>4.0, n_steps=>4, continue=>1, suffix=>"uncap_p2"})
end actions
)BNGL");
        actions::InMemoryActionExecutor executor(*uncappedModel);
        const auto result = executor.executeActions();
        REQUIRE(result.ok);
        REQUIRE(!result.truncated);
        REQUIRE(result.phasesRequested == 2);
        REQUIRE(result.phasesExecuted == 2);
        REQUIRE(result.phases.size() == 2);
        CHECK(result.phases[0].suffix == "uncap_p1");
        CHECK(result.phases[1].suffix == "uncap_p2");
        REQUIRE(result.lastValidTime.has_value());
        CHECK_THAT(*result.lastValidTime, WithinAbs(4.0, 1e-12));
    }
}

TEST_CASE("InMemoryActionExecutor enforces max_agg, max_species, and max_reactions mid-loop",
          "[in_memory_action_executor]") {
    const std::string polymerBngl = R"BNGL(
begin model
begin parameters
  kf 1.0
  kr 0.1
end parameters
begin molecule types
  A(l,r)
end molecule types
begin seed species
  A(l,r) 100
end seed species
begin observables
  Molecules FreeA A(l,r)
end observables
begin reaction rules
  A(l) + A(r) <-> A(l!1).A(r!1) kf, kr
end reaction rules
end model
)BNGL";

    {
        auto model = parseModel(polymerBngl);
        actions::InMemoryActionExecutor executor(*model);
        ast::Action genAction;
        genAction.name = "generate_network";
        genAction.arguments["overwrite"] = "1";
        genAction.arguments["max_agg"] = "4";
        genAction.arguments["max_iter"] = "20";

        actions::InMemoryExecutionOptions opts;
        opts.maxSpeciesBudget = 100;
        opts.maxReactionsBudget = 500;
        executor.generateNetwork(genAction, opts);

        REQUIRE(executor.state().network.has_value());
        CHECK(executor.state().network->species.size() == 4);
        CHECK(executor.state().network->generationPrunedSpecies);
    }

    {
        auto model = parseModel(polymerBngl);
        actions::InMemoryActionExecutor executor(*model);
        ast::Action genAction;
        genAction.name = "generate_network";
        genAction.arguments["overwrite"] = "1";
        genAction.arguments["max_iter"] = "50";

        actions::InMemoryExecutionOptions opts;
        opts.maxSpeciesBudget = 15;
        opts.maxReactionsBudget = 10000;
        // Without max_agg, polymer growth is exponential; mid-loop budget enforcement
        // must throw immediately when crossing 15 species without running all 50 iterations.
        REQUIRE_THROWS_WITH(
            executor.generateNetwork(genAction, opts),
            ContainsSubstring("max_species budget") && ContainsSubstring("16 > 15"));
    }

    {
        auto model = parseModel(polymerBngl);
        actions::InMemoryActionExecutor executor(*model);
        ast::Action genAction;
        genAction.name = "generate_network";
        genAction.arguments["overwrite"] = "1";
        genAction.arguments["max_iter"] = "50";
        genAction.arguments["max_reactions"] = "3";

        actions::InMemoryExecutionOptions opts;
        opts.maxSpeciesBudget = 1000;
        opts.maxReactionsBudget = 1000;
        REQUIRE_THROWS_WITH(
            executor.generateNetwork(genAction, opts),
            ContainsSubstring("max_reactions budget"));
    }
}

TEST_CASE("InMemoryActionExecutor fails closed on host FS actions and ActionDispatch keeps tfun confinement",
          "[in_memory_action_executor]") {
    auto model = parseModel(R"BNGL(
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model

begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>2, save_progress=>1})
end actions
)BNGL");

    actions::InMemoryActionExecutor executor(*model);
    actions::InMemoryExecutionOptions opts;
    opts.failClosedOnHostFs = true;
    REQUIRE_THROWS_WITH(executor.executeActions(opts),
                        ContainsSubstring("HOST_FS_UNSUPPORTED"));

    // Also verify executeProtocol runs compiled protocols cleanly.
    auto protoModel = parseModel(R"BNGL(
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
begin protocol
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>2, suffix=>"proto"})
end protocol
end model
)BNGL");
    actions::InMemoryActionExecutor protoExec(*protoModel);
    const auto protoRes = protoExec.executeProtocol(opts);
    REQUIRE(protoRes.ok);
    REQUIRE(protoRes.phasesExecuted == 1);
    CHECK(protoRes.phases[0].suffix == "proto");

    // Verify native ActionDispatch TFUN confinement remains strict.
    const auto tempRoot =
        std::filesystem::temp_directory_path() / "bng3_pr_b1_tfun_confinement_test";
    std::filesystem::remove_all(tempRoot);
    std::filesystem::create_directories(tempRoot / "model_dir");
    const auto validTfun = tempRoot / "model_dir" / "table.dat";
    {
        std::ofstream out(validTfun);
        out << "0 1\n1 2\n";
    }
    const auto resolved = actions::resolveConfinedModelTfunPath(
        "table.dat", tempRoot / "model_dir");
    CHECK(std::filesystem::weakly_canonical(resolved) ==
          std::filesystem::weakly_canonical(validTfun));
    REQUIRE_THROWS(actions::resolveConfinedModelTfunPath(
        "../outside.dat", tempRoot / "model_dir"));
    REQUIRE_THROWS(actions::resolveConfinedModelTfunPath(
        "/etc/passwd", tempRoot / "model_dir"));
    std::filesystem::remove_all(tempRoot);
}

TEST_CASE("ActionDispatch parses scientific-notation NFsim gml limits and rejects non-integers",
          "[in_memory_action_executor]") {
    const auto tempRoot =
        std::filesystem::temp_directory_path() / "bng3_pr_b1_nf_gml_test";
    std::filesystem::remove_all(tempRoot);
    std::filesystem::create_directories(tempRoot);

    {
        auto model = parseModel(R"BNGL(
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 20
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
begin actions
  simulate({method=>"nf", t_end=>1.0, n_steps=>2, seed=>7, gml=>1e8, utl=>3.0})
end actions
end model
)BNGL");
        const auto sourcePath = tempRoot / "nf_sci.bngl";
        actions::ActionDispatch::execute(*model, sourcePath, false, tempRoot);
        CHECK(std::filesystem::exists(tempRoot / "nf_sci.gdat"));
    }

    {
        auto badModel = parseModel(R"BNGL(
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
begin actions
  simulate_nf({t_end=>1.0, n_steps=>2, seed=>7, param=>"-gml abc"})
end actions
end model
)BNGL");
        REQUIRE_THROWS_WITH(
            actions::ActionDispatch::execute(*badModel, tempRoot / "bad_gml.bngl", false, tempRoot),
            ContainsSubstring("requires an integer value"));
    }

    std::filesystem::remove_all(tempRoot);
}

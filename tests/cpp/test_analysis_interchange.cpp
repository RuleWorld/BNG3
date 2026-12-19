#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cmath>
#include <numbers>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "analysis/BifurcationAnalyzer.hpp"
#include "analysis/BpslEvaluator.hpp"
#include "analysis/CrntAnalyzer.hpp"
#include "analysis/DenseLinAlg.hpp"
#include "analysis/FimAnalyzer.hpp"
#include "analysis/FirstPassageTime.hpp"
#include "analysis/FluxAnalyzer.hpp"
#include "analysis/LnaAnalyzer.hpp"
#include "analysis/NcaAnalyzer.hpp"
#include "analysis/NetworkMetrics.hpp"
#include "analysis/QssaReducer.hpp"
#include "analysis/ParameterEstimation.hpp"
#include "analysis/ResidualAnalyzer.hpp"
#include "compile/StaticValidator.hpp"
#include "compile/SymbolLiveness.hpp"
#include "engine/NetworkGenerator.hpp"
#include "analysis/RuleBlocker.hpp"
#include "engine/OdeIntegrator.hpp"
#include "io/BnglWriter.hpp"
#include "io/ContactMapWriter.hpp"
#include "io/NetReader.hpp"
#include "io/NetWriter.hpp"
#include "io/OmexManifestWriter.hpp"
#include "io/ProcessGraphWriter.hpp"
#include "io/ReactionNetworkGraphWriter.hpp"
#include "io/RegulatoryGraphWriter.hpp"
#include "io/RuleInfluenceGraphWriter.hpp"
#include "io/SbmlReader.hpp"
#include "io/SbmlWriter.hpp"
#include "io/SedmlWriter.hpp"
#include "io/XppOdeWriter.hpp"
#include "parser/BNGAstVisitor.hpp"

using Catch::Approx;

namespace {

std::pair<std::unique_ptr<bng::ast::Model>, bng::engine::GeneratedNetwork>
buildNetwork(const std::string& bngl) {
    auto model = bng::parser::parseModel(bngl);
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator gen(*model);
    auto net = gen.generateNative();
    return {std::move(model), std::move(net)};
}

} // namespace

TEST_CASE("NetWriter::writeToString and NetReader::parseString round-trip", "[interchange][net]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin observables
  Molecules Complex A(b!1).B(a!1)
end observables
begin reaction rules
  Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
)bngl";

    auto [model, net] = buildNetwork(bngl);
    const std::string netText = bng::io::NetWriter::writeToString(*model, net);
    REQUIRE(netText.find("begin parameters") != std::string::npos);
    REQUIRE(netText.find("begin species") != std::string::npos);
    REQUIRE(netText.find("begin reactions") != std::string::npos);

    const auto parsed = bng::io::NetReader::parseString(netText);
    INFO("NetReader error: " << parsed.error);
    REQUIRE(parsed.success);
    CHECK(parsed.parameters.at("kf") == Approx(0.1));
    CHECK(parsed.parameters.at("kr") == Approx(0.05));
    CHECK(parsed.species.size() == net.species.size());
    CHECK(parsed.reactions.size() == net.reactions.size());
}

TEST_CASE("SymbolLiveness detects transitive unused symbols, state-level dead rules, and prunes with numerical invariance", "[diagnostics][liveness]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  k_deg 0.3
  p_unused_leaf 7.0
  p_unused_chain p_unused_leaf * 2
end parameters
begin molecule types
  A(s~u~p)
  UnusedMol()
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  LiveDeg: A(s~u) -> 0 k_deg
  DeadPhosphDeg: A(s~p) -> 0 k_deg
end reaction rules
end model
)bngl";

    auto [model, net] = buildNetwork(bngl);
    const auto rep = bng::compile::SymbolLiveness::analyze(*model, &net);
    CHECK(rep.unusedParameters.size() == 2);
    CHECK(rep.unusedMoleculeTypes.size() == 1);
    REQUIRE(rep.deadRules.size() == 1);
    CHECK(rep.deadRules[0].ruleIndex == 1);
    CHECK_FALSE(rep.deadRules[0].ruleName.empty());

    bng::compile::PruneOptions pOpts;
    pOpts.pruneDeadRules = true;
    const std::string pruned = bng::compile::SymbolLiveness::pruneBngl(bngl, pOpts, &net);
    CHECK(pruned.find("p_unused_leaf") == std::string::npos);
    CHECK(pruned.find("p_unused_chain") == std::string::npos);
    CHECK(pruned.find("UnusedMol") == std::string::npos);
    CHECK(pruned.find("DeadPhosphDeg") == std::string::npos);
    CHECK(pruned.find("LiveDeg") != std::string::npos);

    // Numerical invariance: ODE trajectories match before and after pruning
    auto [pModel, pNet] = buildNetwork(pruned);
    bng::engine::OdeOptions odeOpts;
    odeOpts.tEnd = 5.0;
    odeOpts.nSteps = 10;
    const auto rOrig = bng::engine::OdeIntegrator(*model, net).integrate(odeOpts);
    const auto rPruned = bng::engine::OdeIntegrator(*pModel, pNet).integrate(odeOpts);
    REQUIRE(rOrig.concentrations.size() == rPruned.concentrations.size());
    for (std::size_t i = 0; i < rOrig.concentrations.size(); ++i) {
        CHECK(rOrig.concentrations[i][0] == Approx(rPruned.concentrations[i][0]).margin(1e-9));
    }
}

TEST_CASE("BnglWriter::formatSource preserves comments, aligns columns, and is idempotent", "[interchange][format]") {
    const std::string messy =
        "# header comment\r\n"
        "\r\n\r\n"
        "begin model\r\n"
        "  begin parameters\r\n"
        "    kf   0.1  # fwd\r\n"
        "    k_long_rev   0.05  # rev\r\n"
        "  end parameters\r\n"
        "  begin molecule types\r\n"
        "    A(b)\r\n"
        "    B(a)\r\n"
        "  end molecule types\r\n"
        "  begin seed species\r\n"
        "    A(b)   100\r\n"
        "    B(a)  50\r\n"
        "  end seed species\r\n"
        "  begin observables\r\n"
        "    Molecules  Complex  A(b!1).B(a!1)\r\n"
        "  end observables\r\n"
        "  begin reaction rules\r\n"
        "    Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, k_long_rev # rule comment\r\n"
        "  end reaction rules\r\n"
        "end model\r\n";

    const std::string fmt1 = bng::io::BnglWriter::formatSource(messy);
    const std::string fmt2 = bng::io::BnglWriter::formatSource(fmt1);
    CHECK(fmt1 == fmt2);
    CHECK(fmt1.find('\r') == std::string::npos);
    CHECK(fmt1.find("# header comment") != std::string::npos);
    CHECK(fmt1.find("# fwd") != std::string::npos);
    CHECK(fmt1.find("# rev") != std::string::npos);
    CHECK(fmt1.find("# rule comment") != std::string::npos);

    auto mOrig = bng::parser::parseModel(messy);
    auto mFmt = bng::parser::parseModel(fmt1);
    REQUIRE(mOrig != nullptr);
    REQUIRE(mFmt != nullptr);
    CHECK(mOrig->getParameters().size() == mFmt->getParameters().size());
    CHECK(mOrig->getSeedSpecies().size() == mFmt->getSeedSpecies().size());
    CHECK(mOrig->getReactionRules().size() == mFmt->getReactionRules().size());
}

TEST_CASE("SbmlReader::parseString handles L2/L3 units, functionDefinitions, initialAssignments, rateRules, and zero-delay events", "[interchange][sbml]") {
    const std::string xml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="core_enhanced">
    <listOfUnitDefinitions>
      <unitDefinition id="substance">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="-3"/>
        </listOfUnits>
      </unitDefinition>
      <unitDefinition id="voltage_unit">
        <listOfUnits>
          <unit kind="volt" exponent="1"/>
        </listOfUnits>
      </unitDefinition>
      <unitDefinition id="mass_unit">
        <listOfUnits>
          <unit kind="kilogram" exponent="1"/>
          <unit kind="gram" exponent="-1"/>
        </listOfUnits>
      </unitDefinition>
      <unitDefinition id="avo_unit">
        <listOfUnits>
          <unit kind="avogadro" exponent="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfFunctionDefinitions>
      <functionDefinition id="mm_rate">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>S</ci></bvar>
            <bvar><ci>Vmax</ci></bvar>
            <bvar><ci>Km</ci></bvar>
            <apply><divide/>
              <apply><times/><ci>Vmax</ci><ci>S</ci></apply>
              <apply><plus/><ci>Km</ci><ci>S</ci></apply>
            </apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfCompartments>
      <compartment id="cell" size="2"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="cell" initialConcentration="5" boundaryCondition="false" constant="false"/>
      <species id="Y" compartment="cell" initialConcentration="0" boundaryCondition="true" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="vmax" value="2" constant="true"/>
      <parameter id="km" value="1" constant="true"/>
      <parameter id="k0" value="3" constant="true"/>
      <parameter id="kinit" value="0" constant="true"/>
      <parameter id="vref" value="1" units="voltage_unit" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="kinit">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k0</ci><cn>2</cn></apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <rateRule variable="Y">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><cn>0.5</cn><ci>X</ci></apply>
        </math>
      </rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="X" stoichiometry="1"/></listOfReactants>
        <listOfProducts><speciesReference species="Y" stoichiometry="1"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><ci>mm_rate</ci><ci>X</ci><ci>vmax</ci><ci>km</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="ev1">
        <trigger><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>5</cn></apply>
        </math></trigger>
        <delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="k0"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>)xml";

    const auto parsed = bng::io::SbmlReader::parseString(xml, false, true);
    INFO("SbmlReader error: " << parsed.error);
    REQUIRE(parsed.success);
    CHECK(parsed.unitDefaults.at("volumeUnits") == "litre");
    CHECK(parsed.parameters.at("kinit") == Approx(6.0));
    CHECK_FALSE(parsed.hasRateRules);
    CHECK_FALSE(parsed.hasInitialAssignments);
    CHECK_FALSE(parsed.hasFunctionDefinitions);
    CHECK_FALSE(parsed.hasDelays);
    CHECK_FALSE(parsed.hasUnsupportedEvents);
    REQUIRE(parsed.events.size() == 1);
    CHECK(parsed.species.size() == 2);
    // Y has boundaryCondition="true" constant="false" driven by rateRule -> not prefixed with '$'
    CHECK(parsed.species[1].first.find('$') == std::string::npos);

    const std::string bnglOut = bng::io::SbmlReader::toBnglString(parsed);
    CHECK(bnglOut.find("begin bng3_events version 1") != std::string::npos);
    auto reparsedModel = bng::parser::parseModel(bnglOut);
    REQUIRE(reparsedModel != nullptr);
    CHECK(reparsedModel->getEvents().size() == 1);
}

TEST_CASE("SbmlReader::parseString supports comp, linear algebraicRule, and bounded delays while failing closed on fbc and nonlinear algebraicRule", "[interchange][sbml][diagnostics]") {
    const std::string compXml = R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="false">
  <model id="m"/>
</sbml>)xml";
    const auto compRes = bng::io::SbmlReader::parseString(compXml, false, true);
    INFO("comp error: " << compRes.error);
    REQUIRE(compRes.success);

    const std::string algXml = R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfParameters><parameter id="a" value="1" constant="false"/></listOfParameters>
    <listOfRules>
      <algebraicRule><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>a</ci></math></algebraicRule>
    </listOfRules>
  </model>
</sbml>)xml";
    const auto algRes = bng::io::SbmlReader::parseString(algXml, false, true);
    INFO("linear algebraicRule error: " << algRes.error);
    REQUIRE(algRes.success);

    const std::string delayEvXml = R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfParameters><parameter id="a" value="1" constant="false"/></listOfParameters>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1</cn></apply>
          </math>
        </trigger>
        <delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2.5</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="a"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>)xml";
    const auto delayRes = bng::io::SbmlReader::parseString(delayEvXml, false, true);
    INFO("delay event error: " << delayRes.error);
    REQUIRE(delayRes.success);
    CHECK_FALSE(delayRes.hasDelays);

    const std::string fbcXml = R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2"
      level="3" version="1" fbc:required="false">
  <model id="fbc_m">
    <fbc:listOfObjectives fbc:activeObjective="obj">
      <fbc:objective fbc:id="obj" fbc:type="maximize"/>
    </fbc:listOfObjectives>
  </model>
</sbml>)xml";
    const auto fbcRes = bng::io::SbmlReader::parseString(fbcXml, false, true);
    CHECK_FALSE(fbcRes.success);
    CHECK(fbcRes.error.find("fbc") != std::string::npos);

    const std::string nlAlgXml = R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="nl_alg">
    <listOfParameters><parameter id="a" value="1" constant="false"/></listOfParameters>
    <listOfRules>
      <algebraicRule><math xmlns="http://www.w3.org/1998/Math/MathML">
        <apply><minus/><apply><power/><ci>a</ci><cn>2</cn></apply><cn>4</cn></apply>
      </math></algebraicRule>
    </listOfRules>
  </model>
</sbml>)xml";
    const auto nlAlgRes = bng::io::SbmlReader::parseString(nlAlgXml, false, true);
    CHECK_FALSE(nlAlgRes.success);
    CHECK(nlAlgRes.error.find("algebraicRule") != std::string::npos);

    // Parameter initialAssignment referencing species initial value must fold to numeric
    // in begin parameters (so BNGParser does not reject a species identifier as parameter).
    const std::string speciesParamInitXml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="species_param_init">
    <listOfCompartments>
      <compartment id="default" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="s2" compartment="default" initialConcentration="10" boundaryCondition="false" constant="false"/>
      <species id="s3" compartment="default" initialConcentration="0" boundaryCondition="false" constant="false"/>
      <species id="s4" compartment="default" initialConcentration="250000" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="c1" value="1000" constant="true"/>
      <parameter id="N1" value="2" constant="true"/>
      <parameter id="beta" value="1e-7" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="s3">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>beta</ci><ci>s4</ci><ci>s2</ci></apply>
        </math>
      </initialAssignment>
      <initialAssignment symbol="beta">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><divide/><ci>c1</ci><apply><times/><ci>N1</ci><ci>s4</ci></apply></apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="s4" stoichiometry="1"/></listOfReactants>
        <listOfProducts><speciesReference species="s3" stoichiometry="1"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>beta</ci><ci>s4</ci><ci>s2</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>)xml";
    const auto spInitParsed = bng::io::SbmlReader::parseString(speciesParamInitXml, false, true);
    REQUIRE(spInitParsed.success);
    CHECK(spInitParsed.parameters.at("beta") == Approx(1000.0 / (2.0 * 250000.0)).epsilon(1e-12));
    CHECK(spInitParsed.parameterExpressions.find("beta") == spInitParsed.parameterExpressions.end());
    const std::string spInitBngl = bng::io::SbmlReader::toBnglString(spInitParsed);
    auto [spModel, spNet] = buildNetwork(spInitBngl);
    CHECK(spModel->getParameters().evaluate("beta") == Approx(0.002).epsilon(1e-12));
}

TEST_CASE("SbmlWriter exports multi-phase actions as zero-delay events, de-scales atomizer seeds, and rewrites S#_amt", "[interchange][sbmlwriter]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  __compartment_cell 2.0
  Na 6.022e23
  conc_A 1e-9
  k1 0.1
  S1_amt 1.0
end parameters
begin compartments
  cell 3 __compartment_cell
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() conc_A*Na*__compartment_cell
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k1
end reaction rules
end model
simulate({method=>"ode", t_end=>10, n_steps=>10})
setParameter("k1", 0.5)
setConcentration("@cell:A()", 100)
simulate({method=>"ode", t_end=>20, n_steps=>10, continue=>1})
)bngl";

    auto [model, net] = buildNetwork(bngl);
    const std::string sbml = bng::io::SbmlWriter::write(*model, &net);
    const auto icPos = sbml.find("initialConcentration=\"");
    REQUIRE(icPos != std::string::npos);
    const auto icEnd = sbml.find('"', icPos + 22);
    REQUIRE(icEnd != std::string::npos);
    const double icVal = std::stod(sbml.substr(icPos + 22, icEnd - (icPos + 22)));
    CHECK(icVal == Approx(1e-9).epsilon(1e-12));
    CHECK(sbml.find("hasOnlySubstanceUnits=\"false\"") != std::string::npos);
    CHECK(sbml.find("<listOfEvents>") != std::string::npos);
    CHECK(sbml.find("__bng_phase_1") != std::string::npos);
    CHECK(sbml.find("<assignmentRule variable=") != std::string::npos);

    const auto roundTrip = bng::io::SbmlReader::parseString(sbml, false, true);
    INFO("SbmlReader round-trip error: " << roundTrip.error);
    REQUIRE(roundTrip.success);
    CHECK(roundTrip.events.size() == 1);
}

TEST_CASE("SbmlWriter strips action quotes, deduplicates phase event assignments, and SbmlReader::parse preserves rateRule reaction count", "[interchange][sbml]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  k1 0.1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  Decay: A() -> 0 k1
end reaction rules
end model
simulate({method=>"ode", t_end=>5, n_steps=>10})
setParameter("k1", "0.5")
setParameter("k1", "0.75")
setParameter("undeclared_internal", "1")
setConcentration("A()", "25")
setConcentration("A()", "30")
simulate({method=>"ode", t_end=>10, n_steps=>10, continue=>1})
)bngl";

    auto [model, net] = buildNetwork(bngl);
    const std::string sbml = bng::io::SbmlWriter::write(*model, &net);
    // Quoted numeric literals must emit <cn>, never <ci>_0_75_</ci>
    CHECK(sbml.find("_0_75_") == std::string::npos);
    CHECK(sbml.find("<cn> 0.75 </cn>") != std::string::npos);
    CHECK(sbml.find("<cn> 30 </cn>") != std::string::npos);
    // Undeclared parameter must be skipped (libSBML rule 21211)
    CHECK(sbml.find("undeclared_internal") == std::string::npos);
    // Deduplicated variable="k1" and variable="S1" appear once each (libSBML rule 10305)
    auto countOccurrences = [&](const std::string& needle) {
        std::size_t count = 0;
        std::size_t pos = 0;
        while ((pos = sbml.find(needle, pos)) != std::string::npos) {
            ++count;
            pos += needle.size();
        }
        return count;
    };
    CHECK(countOccurrences("variable=\"k1\"") == 1);
    CHECK(countOccurrences("variable=\"S1\"") == 1);

    // Native SbmlReader::parse(path) preserves XML reaction count for rateRule-only SBML,
    // whereas SbmlReader::parseString() lowers rateRule into a synthetic reaction.
    const std::string rateRuleXml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="rr_only">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfRules>
      <rateRule variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math></rateRule>
    </listOfRules>
  </model>
</sbml>)xml";
    const auto strParsed = bng::io::SbmlReader::parseString(rateRuleXml, false, true);
    REQUIRE(strParsed.success);
    CHECK(strParsed.reactions.size() == 1);

    const auto tmpPath = std::filesystem::temp_directory_path() / "bng3_test_rr_only.xml";
    {
        std::ofstream ofs(tmpPath);
        ofs << rateRuleXml;
    }
    const auto fileParsed = bng::io::SbmlReader::parse(tmpPath, false);
    std::error_code ec;
    std::filesystem::remove(tmpPath, ec);
    REQUIRE(fileParsed.success);
    CHECK(fileParsed.hasRateRules);
    CHECK(fileParsed.reactions.empty());
}

TEST_CASE("All five graph writers emit valid JSON payloads", "[interchange][graphs]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  R(l,Y~U~P)
  L(r)
end molecule types
begin seed species
  R(l,Y~U) 100
  L(r) 50
end seed species
begin observables
  Molecules BoundR R(l!+)
  Molecules PhosR R(Y~P)
end observables
begin reaction rules
  Bind: R(l) + L(r) <-> R(l!1).L(r!1) kf, kr
  Phos: R(l!+,Y~U) -> R(l!+,Y~P) 0.2
end reaction rules
end model
)bngl";
    auto [model, net] = buildNetwork(bngl);

    const auto cmJson = bng::io::ContactMapWriter::toJSON(bng::io::ContactMapWriter::buildContactMap(*model));
    CHECK(cmJson.find("\"nodes\"") != std::string::npos);
    CHECK(cmJson.find("\"component\"") != std::string::npos);
    CHECK(cmJson.find("\"edges\"") != std::string::npos);

    const auto regJson = bng::io::RegulatoryGraphWriter::toJSON(bng::io::RegulatoryGraphWriter::build(*model, net));
    CHECK(regJson.find("\"ruleNames\"") != std::string::npos);
    CHECK(regJson.find("\"observableNames\"") != std::string::npos);

    const auto rinfJson = bng::io::RuleInfluenceGraphWriter::toJSON(bng::io::RuleInfluenceGraphWriter::build(net));
    CHECK(rinfJson.find("\"ruleNames\"") != std::string::npos);

    const auto rnJson = bng::io::ReactionNetworkGraphWriter::toJSON(bng::io::ReactionNetworkGraphWriter::build(net));
    CHECK(rnJson.find("\"nodes\"") != std::string::npos);
    CHECK(rnJson.find("\"type\": \"species\"") != std::string::npos);

    const auto procJson = bng::io::ProcessGraphWriter::toJSON(bng::io::ProcessGraphWriter::build(net));
    CHECK(procJson.find("\"nodes\"") != std::string::npos);
    CHECK(procJson.find("\"type\": \"reaction\"") != std::string::npos);
}

TEST_CASE("SedmlWriter, OmexManifestWriter, and XppOdeWriter", "[interchange][sedml][omex][xpp]") {
    const std::string bngl = R"bngl(
begin model
begin parameters
  k1 0.2
  k2 0.1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  $B() 50
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  R1: A() -> 0 k1
end reaction rules
end model
)bngl";
    auto [model, net] = buildNetwork(bngl);

    CHECK(bng::io::SedmlWriter::kisaoForMethod("ode") == "KISAO:0000019");
    CHECK(bng::io::SedmlWriter::kisaoForMethod("ssa") == "KISAO:0000029");
    CHECK(bng::io::SedmlWriter::kisaoForMethod("nf") == "KISAO:0000263");

    bng::io::SedmlOptions sedOpts;
    sedOpts.method = "ssa";
    sedOpts.tEnd = 50.0;
    const auto sedml = bng::io::SedmlWriter::write(*model, sedOpts);
    CHECK(sedml.find("KISAO:0000029") != std::string::npos);
    CHECK(sedml.find("A_obs") != std::string::npos);

    bng::io::OmexOptions omexOpts;
    omexOpts.bnglCode = bngl;
    omexOpts.metadata.title = "Decay Test";
    omexOpts.metadata.creators = {"BNG3"};
    const auto bundle = bng::io::OmexManifestWriter::buildArchiveBundle(*model, omexOpts);
    CHECK(bundle.metadataRdf.find("Decay Test") != std::string::npos);
    const auto parsedEntries = bng::io::OmexManifestWriter::parseManifest(bundle.manifestXml);
    CHECK(parsedEntries.size() >= 3);

    const auto xpp = bng::io::XppOdeWriter::write(*model, net);
    CHECK(xpp.find("par k1=0.2") != std::string::npos);
    CHECK(xpp.find("init S1=100") != std::string::npos);
    CHECK(xpp.find("dS2/dt=0") != std::string::npos);
}

TEST_CASE("RuleBlocker diagnoses missing-seed, state-blocked, bond-blocked, compartment-blocked rules and traces provenance", "[engine][rule_blocker]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k 0.5
end parameters
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 10 PM
end compartments
begin molecule types
  A(b,s~u~p)
  B(a)
  Ghost()
end molecule types
begin seed species
  @CP:A(b,s~u) 100
  @CP:B(a) 50
end seed species
begin reaction rules
  # Active rule: A(s~u) -> 0
  ActiveDeg: @CP:A(b,s~u) -> 0 k
  # Missing seed molecule
  BlockedMissing: Ghost() -> 0 k
  # Compartment mismatch (A only exists in CP, not EC)
  BlockedComp: @EC:A(b,s~u) -> 0 k
  # State mismatch (s~p is never produced)
  BlockedState: @CP:A(b,s~p) -> 0 k
  # Bond mismatch (A and B never bind)
  BlockedBond: @CP:A(b!1).B(a!1) -> 0 k
end reaction rules
end model
)bngl");

    const auto rb = bng::engine::RuleBlocker::analyzeBlockedRules(*model, net);
    CHECK(rb.totalRules == 5);
    CHECK(rb.activeRules == 1);
    REQUIRE(rb.blockedRules.size() == 4);
    CHECK(rb.blockedRules[0].blockedPatterns[0].reason == "MISSING_MOLECULE_TYPE");
    CHECK(rb.blockedRules[1].blockedPatterns[0].reason == "COMPARTMENT_MISMATCH");
    CHECK(rb.blockedRules[2].blockedPatterns[0].reason == "STATE_MISMATCH");
    CHECK(rb.blockedRules[3].blockedPatterns[0].reason == "BOND_MISMATCH");
    CHECK(rb.toJSON().find("\"STATE_MISMATCH\"") != std::string::npos);

    // Provenance trace on a 2-step synthesis cascade: A(s~0) -> A(s~1) -> A(s~2)
    auto [m2, net2] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 0.5
  k2 0.2
end parameters
begin molecule types
  A(s~0~1~2)
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin reaction rules
  Step1: A(s~0) -> A(s~1) k1
  Step2: A(s~1) -> A(s~2) k2
end reaction rules
end model
)bngl");
    REQUIRE(net2.species.size() == 3);
    // Find species A(s~2)
    std::size_t idx2 = 999;
    for (std::size_t i = 0; i < net2.species.size(); ++i) {
        if (net2.species.get(i).canonicalName().find("s~2") != std::string::npos) idx2 = i;
    }
    REQUIRE(idx2 < net2.species.size());
    const auto prov = bng::engine::RuleBlocker::traceSpeciesProvenance(net2, idx2);
    CHECK(prov.reachable);
    CHECK_FALSE(prov.isSeedSpecies);
    CHECK(prov.minDepth == 2);
    REQUIRE(prov.steps.size() == 2);
    CHECK(prov.steps[0].depth == 1);
    CHECK(prov.steps[1].depth == 2);
    CHECK(prov.toJSON().find("\"minDepth\": 2") != std::string::npos);
}

TEST_CASE("RuleBlocker isolates only the blocked reactant in multi-reactant rules", "[engine][rule_blocker]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kf 1.0
end parameters
begin molecule types
  A(b)
  B(a,s~u~p)
end molecule types
begin seed species
  A(b) 10
  B(a,s~u) 10
end seed species
begin reaction rules
  PartialBlocked: A(b) + B(a,s~p) -> A(b!1).B(a!1,s~p) kf
end reaction rules
end model
)bngl");

    const auto report = bng::engine::RuleBlocker::analyzeBlockedRules(*model, net);
    REQUIRE(report.blockedRules.size() == 1);
    REQUIRE(report.blockedRules[0].blockedPatterns.size() == 1);
    CHECK(report.blockedRules[0].blockedPatterns[0].patternIndex == 1);
    CHECK(report.blockedRules[0].blockedPatterns[0].reason == "STATE_MISMATCH");
}

TEST_CASE("DenseLinAlg verifies RREF, SVD, Francis QR complex eigen, and Bartels-Stewart Lyapunov", "[analysis][linalg]") {
    bng::analysis::DenseMatrix A(2, 2);
    A(0, 0) = -1.0; A(0, 1) = 2.0;
    A(1, 0) = -2.0; A(1, 1) = -1.0; // eigenvalues -1 +/- 2i

    const auto eigs = bng::analysis::DenseLinAlg::francisQrEigen(A);
    REQUIRE(eigs.size() == 2);
    CHECK(eigs[0].real() == Approx(-1.0).margin(1e-10));
    CHECK(std::abs(eigs[0].imag()) == Approx(2.0).margin(1e-10));

    bng::analysis::DenseMatrix Q(2, 2);
    Q(0, 0) = 4.0; Q(0, 1) = 1.0;
    Q(1, 0) = 1.0; Q(1, 1) = 3.0;
    const auto Sigma = bng::analysis::DenseLinAlg::solveLyapunov(A, Q);
    const auto R = A.matmul(Sigma).matmul(bng::analysis::DenseMatrix::identity(2));
    const auto RT = Sigma.matmul(A.transpose());
    double resSq = 0.0;
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            const double d = R(i, j) + RT(i, j) + Q(i, j);
            resSq += d * d;
        }
    }
    CHECK(std::sqrt(resSq) < 1e-10);

    // Zero matrix edge cases (2x2 and 3x3): must deflate cleanly without NaN
    {
        const bng::analysis::DenseMatrix Z2(2, 2, 0.0);
        const auto schur2 = bng::analysis::DenseLinAlg::francisQrSchur(Z2);
        REQUIRE(schur2.eigenvalues.size() == 2);
        for (const auto& ev : schur2.eigenvalues) {
            CHECK(std::isfinite(ev.real()));
            CHECK(std::isfinite(ev.imag()));
            CHECK(ev.real() == Approx(0.0).margin(1e-12));
            CHECK(ev.imag() == Approx(0.0).margin(1e-12));
        }

        const bng::analysis::DenseMatrix Z3(3, 3, 0.0);
        const auto schur3 = bng::analysis::DenseLinAlg::francisQrSchur(Z3);
        REQUIRE(schur3.eigenvalues.size() == 3);
        for (const auto& ev : schur3.eigenvalues) {
            CHECK(std::isfinite(ev.real()));
            CHECK(std::isfinite(ev.imag()));
            CHECK(ev.real() == Approx(0.0).margin(1e-12));
            CHECK(ev.imag() == Approx(0.0).margin(1e-12));
        }

        // LnaAnalyzer on 3-species 2-reaction zero-flux model (2x2 reducedJacobian == 0):
        // previously caused Francis QR NaN; now cleanly identifies singular zero Jacobian
        auto [zModel, zNet] = buildNetwork(R"bngl(
begin model
begin parameters
  k0 0.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 5
  B() 7
  C() 2
end seed species
begin reaction rules
  R0: A() -> B() k0
  R1: B() -> C() k0
end reaction rules
end model
)bngl");
        CHECK_THROWS_AS(
            bng::analysis::LnaAnalyzer::analyzeAtState(*zModel, zNet, {5.0, 7.0, 2.0}),
            std::runtime_error);
    }
}

TEST_CASE("CrntAnalyzer verifies Deficiency Zero/One theorems, $X clamping, and inactive filtering", "[analysis][crnt]") {
    // Reversible A <-> B: deficiency 0, weakly reversible
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 1.0
  k2 0.5
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  $C() 5
end seed species
begin reaction rules
  R1: A() + C() -> B() + C() k1
  R2: B() -> A() k2
end reaction rules
end model
)bngl");
        const auto crnt = bng::analysis::CrntAnalyzer::analyze(*model, net);
        CHECK(crnt.eligibleForDynamicalTheorem);
        CHECK(crnt.numComplexes == 2);
        CHECK(crnt.numLinkageClasses == 1);
        CHECK(crnt.stoichRank == 1);
        CHECK(crnt.deficiency == 0);
        CHECK(crnt.isWeaklyReversible);
        CHECK(crnt.deficiencyZeroVerdict == "UNIQUE_POSITIVE_EQUILIBRIUM_STABLE");
        CHECK(crnt.conservationLaws.rows == 1);

        // Conservation laws helper on A + B <-> C with clamped $D
        auto [cModel, cNet] = buildNetwork(R"bngl(
begin model
begin parameters
  kf 0.1
  kr 0.2
end parameters
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species
  A() 10
  B() 15
  C() 5
  $D() 100
end seed species
begin reaction rules
  R1: A() + B() <-> C() kf, kr
end reaction rules
end model
)bngl");
        const auto lawsRes = bng::analysis::CrntAnalyzer::analyzeConservationLaws(*cModel, cNet);
        CHECK(lawsRes.numDynamicSpecies == 3);
        CHECK(lawsRes.stoichRank == 1);
        CHECK(lawsRes.numLaws == 2);
        REQUIRE(lawsRes.laws.size() == 2);
        for (const auto& law : lawsRes.laws) {
            CHECK(law.weights[3] == Approx(0.0).margin(1e-12)); // $D excluded
            CHECK(!law.expression.empty());
        }
        const std::string lawsJson = lawsRes.toJSON();
        CHECK(lawsJson.find("\"numLaws\": 2") != std::string::npos);
    }

    // Irreversible A -> B (plus zero-rate inactive reaction C -> D): deficiency 0, not WR
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 1.0
  k0 0.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 5
end seed species
begin reaction rules
  R1: A() -> B() k1
  R0: B() -> C() k0
end reaction rules
end model
)bngl");
        const auto crnt = bng::analysis::CrntAnalyzer::analyze(*model, net);
        CHECK(crnt.inactiveReactionIndices.size() == 1);
        CHECK(crnt.deficiency == 0);
        CHECK_FALSE(crnt.isWeaklyReversible);
        CHECK(crnt.deficiencyZeroVerdict == "NO_POSITIVE_EQUILIBRIUM_OR_UNSTABLE");
    }

    // Edelstein network: global deficiency = 1, but sum(delta_l) = 0 + 0 != delta => NOT_APPLICABLE
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 1.0
  k2 1.0
  k3 1.0
  k4 1.0
  k5 1.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 1
  B() 1
  C() 0
end seed species
begin reaction rules
  R1: A() -> A() + A() k1
  R2: A() + A() -> A() k2
  R3: A() + B() -> C() k3
  R4: C() -> A() + B() k4
  R5: C() -> B() k5
end reaction rules
end model
)bngl");
        const auto crnt = bng::analysis::CrntAnalyzer::analyze(*model, net);
        CHECK(crnt.deficiency == 1);
        CHECK(crnt.deficiencyOneVerdict == "NOT_APPLICABLE");
    }

    // Deficiency One applicable network: 0 -> A, A <-> 2A (n=3, l=1, s=1 => delta=delta_1=1, 1 terminal SCC)
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k0 1.0
  k1 1.0
  k2 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  R0: 0 -> A() k0
  R1: A() -> A() + A() k1
  R2: A() + A() -> A() k2
end reaction rules
end model
)bngl");
        const auto crnt = bng::analysis::CrntAnalyzer::analyze(*model, net);
        CHECK(crnt.deficiency == 1);
        CHECK(crnt.numTerminalStrongLinkageClasses == 1);
        CHECK(crnt.deficiencyOneVerdict == "MULTISTABILITY_POSSIBLE");
    }
}

TEST_CASE("QssaReducer accepts Michaelis-Menten with timescale gap and rejects non-separated systems", "[analysis][qssa]") {
    // 1) Canonical Michaelis-Menten: E + S <-> ES -> E + P
    // E_tot = 1 << S0 = 100, k_off + k_cat = 20 >> k_on * E_tot = 0.2
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kon 0.2
  koff 10.0
  kcat 10.0
end parameters
begin molecule types
  E(s)
  S(e)
  P()
end molecule types
begin seed species
  E(s) 1.0
  S(e) 100.0
  P() 0.0
end seed species
begin reaction rules
  Bind: E(s) + S(e) <-> E(s!1).S(e!1) kon, koff
  Cat: E(s!1).S(e!1) -> E(s) + P() kcat
end reaction rules
end model
)bngl");
        bng::analysis::QssaOptions opts;
        opts.tEnd = 10.0;
        opts.nSteps = 40;
        const auto q = bng::analysis::QssaReducer::reduce(*model, net, opts);
        INFO("QSSA rejectionReason: " << q.rejectionReason);
        CHECK(q.accepted);
        CHECK(q.timescaleGapRatio > 10.0);
        CHECK(q.fastSpeciesIndices.size() == 1);
        CHECK(q.maxRelativeError < 0.05);
        CHECK(q.toJSON().find("\"accepted\": true") != std::string::npos);
    }

    // 2) Non-separated cascade: A -> B -> C with equal rates (k1 = 1.0, k2 = 1.1)
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 1.0
  k2 1.1
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 100.0
  B() 0.0
  C() 0.0
end seed species
begin reaction rules
  R1: A() -> B() k1
  R2: B() -> C() k2
end reaction rules
end model
)bngl");
        const auto q = bng::analysis::QssaReducer::reduce(*model, net);
        CHECK_FALSE(q.accepted);
        CHECK_FALSE(q.rejectionReason.empty());
        CHECK(q.timescaleGapRatio < 10.0);
    }
}

TEST_CASE("QssaReducer handles sub-unit Goldbeter-Koshland concentrations with accurate relative error", "[analysis][qssa]") {
    // Goldbeter-Koshland covalent modification cycle with fast enzyme complexes (E1 << W_tot, E2 << W_tot)
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  a1 100.0
  d1 50.0
  k1 20.0
  a2 100.0
  d2 50.0
  k2 15.0
end parameters
begin molecule types
  W(s~u~p)
  E1(b)
  E2(b)
end molecule types
begin seed species
  W(s~u) 1.0
  W(s~p) 0.0
  E1(b) 0.01
  E2(b) 0.01
end seed species
begin reaction rules
  Bind1: W(s~u) + E1(b) <-> W(s~u!1).E1(b!1) a1, d1
  Cat1:  W(s~u!1).E1(b!1) -> W(s~p) + E1(b) k1
  Bind2: W(s~p) + E2(b) <-> W(s~p!1).E2(b!1) a2, d2
  Cat2:  W(s~p!1).E2(b!1) -> W(s~u) + E2(b) k2
end reaction rules
end model
)bngl");

    bng::analysis::QssaOptions opts;
    opts.tEnd = 10.0;
    opts.nSteps = 40;
    opts.minTimescaleGap = 10.0;
    opts.maxAllowedRelativeError = 0.05;
    const auto qRes = bng::analysis::QssaReducer::reduce(*model, net, opts);
    CHECK(qRes.accepted);
    CHECK(qRes.timescaleGapRatio > 10.0);
    CHECK(qRes.fastSpeciesNames.size() == 2);
    CHECK(qRes.slowSpeciesNames.size() == 1);
    CHECK(std::isfinite(qRes.maxRelativeError));
    CHECK(qRes.maxRelativeError < 0.05);
}

TEST_CASE("FluxAnalyzer matches OdeIntegrator::derivs exactly", "[analysis][flux]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 0.3
  k2 0.1
  vmax 2.0
  km 5.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 20
  B() 5
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  R1: A() -> B() MM(vmax, km)
  R2: B() -> A() k2
end reaction rules
end model
)bngl");

    bng::engine::OdeIntegrator integ(*model, net);
    bng::engine::OdeOptions opts;
    opts.method = "cvode";
    opts.tEnd = 5.0;
    opts.nSteps = 20;
    const auto sim = integ.integrate(opts);

    const auto trajFlux = bng::analysis::FluxAnalyzer::analyzeTrajectory(*model, net, sim);
    CHECK(trajFlux.maxTrajectoryResidual < 1e-10);
    // Conservation: d(A+B)/dt == 0 => integrated production of B minus A equals delta
    const double deltaB = sim.concentrations.back()[1] - sim.concentrations.front()[1];
    const double integratedNetB = trajFlux.integratedReactionFlux[0] - trajFlux.integratedReactionFlux[1];
    CHECK(deltaB == Approx(integratedNetB).margin(1e-2));
}

TEST_CASE("FimAnalyzer detects exact sensitivities, collinear nullspace, and handles zero rank", "[analysis][fim]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 0.2
  k2 0.5
  kunused 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  R1: A() -> 0 k1*k2
end reaction rules
end model
)bngl");

    bng::analysis::FimOptions fopts;
    fopts.parameterNames = {"k1", "k2", "kunused"};
    fopts.odeOptions.tEnd = 10.0;
    fopts.odeOptions.nSteps = 20;
    const auto fim = bng::analysis::FimAnalyzer::analyze(*model, net, fopts);
    // k1*k2 product means k1 and k2 are structurally collinear, kunused has zero sensitivity => rank == 1
    CHECK(fim.rank == 1);
    CHECK(fim.unidentifiableParameters.size() == 1);
    CHECK(fim.unidentifiableParameters[0] == "kunused");
    CHECK(fim.nullspaceVectors.size() == 2);
    CHECK(std::isfinite(fim.regularizedConditionNumber));

    // Zero-rank edge case via analyzeJacobian
    bng::analysis::DenseMatrix zeroJ(5, 2, 0.0);
    const auto zeroFim = bng::analysis::FimAnalyzer::analyzeJacobian(zeroJ, {"p1", "p2"});
    CHECK(zeroFim.rank == 0);
    CHECK(zeroFim.regularizedConditionNumber == Approx(1.0));

    // Verify full FIM matrix and vector serialization in FimResult::toJSON() (#1197)
    const std::string fimJson = fim.toJSON();
    CHECK(fimJson.find("\"fisherMatrix\": [") != std::string::npos);
    CHECK(fimJson.find("\"correlationMatrix\": [") != std::string::npos);
    CHECK(fimJson.find("\"covarianceMatrix\": [") != std::string::npos);
    CHECK(fimJson.find("\"eigenvectors\": [") != std::string::npos);
    CHECK(fimJson.find("\"vif\": [") != std::string::npos);
    CHECK(fimJson.find("\"normalizedEigenvalues\": [") != std::string::npos);
    CHECK(fimJson.find("\"nullspaceVectors\": [") != std::string::npos);
    REQUIRE(fim.fisherMatrix.rows == 3);
    REQUIRE(fim.fisherMatrix.cols == 3);
    REQUIRE(fim.correlationMatrix.rows == 3);
    REQUIRE(fim.correlationMatrix.cols == 3);
    REQUIRE(fim.covarianceMatrix.rows == 3);
    REQUIRE(fim.covarianceMatrix.cols == 3);
    REQUIRE(fim.eigenvectors.rows == 3);
    REQUIRE(fim.eigenvectors.cols == 3);
    REQUIRE(fim.vif.size() == 3);
    REQUIRE(fim.normalizedEigenvalues.size() == 3);
    for (std::size_t i = 0; i < 3; ++i) {
        CHECK(fim.correlationMatrix(i, i) == Approx(1.0).margin(1e-12));
        for (std::size_t j = 0; j < 3; ++j) {
            CHECK(fim.fisherMatrix(i, j) == Approx(fim.fisherMatrix(j, i)).margin(1e-12));
            CHECK(fim.correlationMatrix(i, j) == Approx(fim.correlationMatrix(j, i)).margin(1e-12));
        }
    }
}

TEST_CASE("FimAnalyzer exact forward sensitivities match analytic derivatives and central FD within 1e-7", "[analysis][fim][sensitivities]") {
    // 1) Analytic 1st-order decay: A(t) = A0 * exp(-k * t)
    // Exact: dA/dk = -t * A0 * exp(-k*t), dA/dA0 = exp(-k*t)
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k 0.3
  A0 100.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
)bngl");
        bng::analysis::FimOptions exactOpts;
        exactOpts.parameterNames = {"k", "A0"};
        exactOpts.observableNames = {"A_obs"};
        exactOpts.odeOptions.tStart = 0.0;
        exactOpts.odeOptions.tEnd = 5.0;
        exactOpts.odeOptions.nSteps = 10;
        exactOpts.useExactSensitivities = true;

        const auto exactFim = bng::analysis::FimAnalyzer::analyze(*model, net, exactOpts);
        CHECK(exactFim.sensitivityMode == "exact_forward");
        CHECK(exactFim.toJSON().find("\"sensitivityMode\": \"exact_forward\"") != std::string::npos);
        REQUIRE(exactFim.jacobian.rows == 11);
        REQUIRE(exactFim.jacobian.cols == 2);

        for (std::size_t i = 0; i <= 10; ++i) {
            const double t = 0.5 * static_cast<double>(i);
            const double exact_dA_dk = -t * 100.0 * std::exp(-0.3 * t);
            const double exact_dA_dA0 = std::exp(-0.3 * t);
            CHECK(exactFim.jacobian(i, 0) == Approx(exact_dA_dk).margin(1e-7));
            CHECK(exactFim.jacobian(i, 1) == Approx(exact_dA_dA0).margin(1e-7));
        }

        // Verify explicit finite-difference fallback mode
        bng::analysis::FimOptions fdOpts = exactOpts;
        fdOpts.useExactSensitivities = false;
        const auto fdFim = bng::analysis::FimAnalyzer::analyze(*model, net, fdOpts);
        CHECK(fdFim.sensitivityMode == "finite_difference");
        for (std::size_t i = 0; i <= 10; ++i) {
            CHECK(exactFim.jacobian(i, 0) == Approx(fdFim.jacobian(i, 0)).margin(1e-5));
            CHECK(exactFim.jacobian(i, 1) == Approx(fdFim.jacobian(i, 1)).margin(1e-5));
        }
    }

    // 2) Coupled nonlinear reversible binding: A + B <-> AB
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kf 0.01
  kr 0.2
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 50
  B(a) 30
end seed species
begin observables
  Molecules Complex A(b!1).B(a!1)
end observables
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
)bngl");
        bng::analysis::FimOptions exactOpts;
        exactOpts.parameterNames = {"kf", "kr"};
        exactOpts.observableNames = {"Complex"};
        exactOpts.odeOptions.tStart = 0.0;
        exactOpts.odeOptions.tEnd = 4.0;
        exactOpts.odeOptions.nSteps = 8;
        exactOpts.odeOptions.rtol = 1e-10;
        exactOpts.odeOptions.atol = 1e-12;
        exactOpts.useExactSensitivities = true;
        const auto ex = bng::analysis::FimAnalyzer::analyze(*model, net, exactOpts);
        CHECK(ex.sensitivityMode == "exact_forward");

        bng::analysis::FimOptions fdOpts = exactOpts;
        fdOpts.useExactSensitivities = false;
        fdOpts.relStep = 1e-5;
        const auto fd = bng::analysis::FimAnalyzer::analyze(*model, net, fdOpts);
        CHECK(fd.sensitivityMode == "finite_difference");
        for (std::size_t i = 0; i < ex.jacobian.rows; ++i) {
            CHECK(ex.jacobian(i, 0) == Approx(fd.jacobian(i, 0)).epsilon(1e-5).margin(1e-6));
            CHECK(ex.jacobian(i, 1) == Approx(fd.jacobian(i, 1)).epsilon(1e-5).margin(1e-6));
        }
    }
}

TEST_CASE("FimAnalyzer exact sensitivities handle nonzero sampleTimes start, derived params, and constant species", "[analysis][fim]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k2 2*k1
  k1 0.3
  A0 50.0
end parameters
begin molecule types
  A()
  B()
  E()
end molecule types
begin seed species
  A() A0
  B() 0
  $E() 2.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  R1: A() + E() -> B() + E() k2
end reaction rules
end model
)bngl");

    bng::analysis::FimOptions exactOpts;
    exactOpts.parameterNames = {"k2", "k1", "A0"};
    exactOpts.useExactSensitivities = true;
    exactOpts.odeOptions.tStart = 0.0;
    exactOpts.odeOptions.tEnd = 4.0;
    exactOpts.odeOptions.sampleTimes = {1.0, 2.0, 4.0};

    bng::analysis::FimOptions fdOpts = exactOpts;
    fdOpts.useExactSensitivities = false;

    const auto exactRes = bng::analysis::FimAnalyzer::analyze(*model, net, exactOpts);
    const auto fdRes = bng::analysis::FimAnalyzer::analyze(*model, net, fdOpts);

    REQUIRE(exactRes.sensitivityMode == "exact_forward");
    REQUIRE(fdRes.sensitivityMode == "finite_difference");
    REQUIRE(exactRes.jacobian.rows == fdRes.jacobian.rows);
    REQUIRE(exactRes.jacobian.cols == fdRes.jacobian.cols);

    // Analytic check at t in {1, 2, 4}: rate = k2 * E = 4 * k1, A(t) = A0 * exp(-4*k1*t)
    // dA/dk1 (with k2=2*k1 active!) = -4 * t * A(t)
    const double tVals[3] = {1.0, 2.0, 4.0};
    for (std::size_t ti = 0; ti < 3; ++ti) {
        const double t = tVals[ti];
        const double aVal = 50.0 * std::exp(-4.0 * 0.3 * t);
        const double analytic_dA_dk1 = -4.0 * t * aVal;
        CHECK(exactRes.jacobian(ti * 2 + 0, 1) == Approx(analytic_dA_dk1).margin(1e-6));
        for (std::size_t j = 0; j < exactRes.jacobian.cols; ++j) {
            CHECK(exactRes.jacobian(ti * 2 + 0, j) == Approx(fdRes.jacobian(ti * 2 + 0, j)).margin(1e-5));
            CHECK(exactRes.jacobian(ti * 2 + 1, j) == Approx(fdRes.jacobian(ti * 2 + 1, j)).margin(1e-5));
        }
    }
}


TEST_CASE("LnaAnalyzer reproduces exact birth-death Fano=1, $A zero variance, and dimerization SSA variance", "[analysis][lna]") {
    // 1) Birth-death 0 -> A (kp), A -> 0 (kd): analytic mean = kp/kd, var = kp/kd, Fano = 1
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kp 40.0
  kd 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  $B() 50
end seed species
begin reaction rules
  Birth: 0 -> A() kp
  Death: A() -> 0 kd
end reaction rules
end model
)bngl");
        const auto lna = bng::analysis::LnaAnalyzer::analyzeSteadyState(*model, net);
        CHECK(lna.isStable);
        CHECK(lna.isCovariancePsd);
        CHECK(lna.lyapunovResidual < 1e-10);
        CHECK(lna.steadyState[0] == Approx(80.0).margin(1e-3));
        CHECK(lna.variances[0] == Approx(80.0).margin(1e-3));
        CHECK(lna.fanoFactors[0] == Approx(1.0).margin(1e-3));
        // $B is clamped -> exact zero variance
        CHECK(lna.variances[1] == Approx(0.0).margin(1e-12));
    }

    // 2) Reversible heterodimerization A + B <-> C: conserved moiety forces PSD reduced LNA matching SSA variance
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kf 0.005
  kr 0.2
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 100
end seed species
begin reaction rules
  Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
)bngl");
        const auto lna = bng::analysis::LnaAnalyzer::analyzeSteadyState(*model, net);
        CHECK(lna.reducedDim == 1);
        CHECK(lna.isStable);
        CHECK(lna.isCovariancePsd);

        // Compare against batched SSA ensemble variance
        bng::engine::OdeIntegrator ssaInteg(*model, net);
        bng::engine::OdeOptions ssaOpts;
        ssaOpts.method = "ssa";
        ssaOpts.tEnd = 20.0;
        ssaOpts.nSteps = 10;
        ssaOpts.batchSize = 400;
        ssaOpts.batchGpuPreferred = false;
        ssaOpts.seed = 12345;
        const auto ssaRes = ssaInteg.integrate(ssaOpts);
        REQUIRE(!ssaRes.batchStdDevs.empty());
        const double ssaVar = ssaRes.batchStdDevs.back()[0] * ssaRes.batchStdDevs.back()[0];
        CHECK(lna.variances[0] == Approx(ssaVar).epsilon(0.25));
    }
}

TEST_CASE("BifurcationAnalyzer detects bistable hysteresis and Hopf bifurcation", "[analysis][bifurcation]") {
    // Saddle-node / hysteresis on dx/dt = mu + 3*x - x^3 (critical folds at mu = +/- 2)
    bng::analysis::BifurcationOptions snOpts;
    snOpts.parameterName = "mu";
    snOpts.paramMin = -3.0;
    snOpts.paramMax = 3.0;
    snOpts.numSteps = 61;
    snOpts.bidirectional = true;
    const auto snRes = bng::analysis::BifurcationAnalyzer::analyzeCustomRhs(
        [](double mu, const std::vector<double>& y, std::vector<double>& f) {
            f[0] = mu + 3.0 * y[0] - y[0] * y[0] * y[0];
        },
        {-2.0}, {"x"}, snOpts);
    CHECK(snRes.hasBistability);
    CHECK(snRes.hasSaddleNode);

    // Stiffness analyzer on stiff vs non-stiff ODE networks
    {
        auto [stiffModel, stiffNet] = buildNetwork(R"bngl(
begin model
begin parameters
  k_fast 10000.0
  k_slow 0.01
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 100
end seed species
begin reaction rules
  Rfast: A() -> 0 k_fast
  Rslow: B() -> 0 k_slow
end reaction rules
end model
)bngl");
        const auto stiff = bng::analysis::BifurcationAnalyzer::analyzeStiffness(*stiffModel, stiffNet);
        CHECK(stiff.isStiff);
        CHECK(stiff.category == "severe");
        CHECK(stiff.stiffnessRatio == Approx(1e6).epsilon(1e-4));
        CHECK(stiff.rateDynamicRange == Approx(1e6).epsilon(1e-4));
        CHECK(stiff.toJSON().find("\"category\": \"severe\"") != std::string::npos);

        auto [mildModel, mildNet] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 1.0
  k2 2.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 100
end seed species
begin reaction rules
  R1: A() -> 0 k1
  R2: B() -> 0 k2
end reaction rules
end model
)bngl");
        const auto mild = bng::analysis::BifurcationAnalyzer::analyzeStiffness(*mildModel, mildNet);
        CHECK_FALSE(mild.isStiff);
        CHECK(mild.category == "mild");
        CHECK(mild.stiffnessRatio == Approx(2.0).epsilon(1e-4));
    }

    // Hopf normal form: dx/dt = mu*x - 2*y - x*(x^2+y^2), dy/dt = 2*x + mu*y - y*(x^2+y^2)
    bng::analysis::BifurcationOptions hopfOpts;
    hopfOpts.parameterName = "mu";
    hopfOpts.paramMin = -1.0;
    hopfOpts.paramMax = 1.0;
    hopfOpts.numSteps = 21;
    hopfOpts.bidirectional = false;
    const auto hopfRes = bng::analysis::BifurcationAnalyzer::analyzeCustomRhs(
        [](double mu, const std::vector<double>& y, std::vector<double>& f) {
            const double r2 = y[0] * y[0] + y[1] * y[1];
            f[0] = mu * y[0] - 2.0 * y[1] - y[0] * r2;
            f[1] = 2.0 * y[0] + mu * y[1] - y[1] * r2;
        },
        {0.0, 0.0}, {"x", "y"}, hopfOpts);
    CHECK(hopfRes.hasHopf);
    bool foundOmega2 = false;
    for (const auto& b : hopfRes.bifurcations) {
        if (b.type == "HOPF" && b.paramValue == Approx(0.0).margin(0.15) &&
            b.frequency == Approx(2.0).margin(1e-3)) {
            foundOmega2 = true;
        }
    }
    CHECK(foundOmega2);

    // Real BNGL mass-action Schlogl bistable model: dX/dt = 6*X^2 - 3*X^3 + 0.25 - k4*X
    auto [schModel, schNet] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 12.0
  k2 6.0
  k3 0.25
  k4 2.8
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0.1
end seed species
begin reaction rules
  R1: X() + X() -> X() + X() + X() k1
  R2: X() + X() + X() -> X() + X() k2
  R3: 0 -> X() k3
  R4: X() -> 0 k4
end reaction rules
end model
)bngl");
    bng::analysis::BifurcationOptions bnglBifOpts;
    bnglBifOpts.parameterName = "k4";
    bnglBifOpts.paramMin = 2.0;
    bnglBifOpts.paramMax = 3.6;
    bnglBifOpts.numSteps = 33;
    bnglBifOpts.bidirectional = true;
    const auto bnglBifRes = bng::analysis::BifurcationAnalyzer::analyze(*schModel, schNet, bnglBifOpts);
    CHECK(bnglBifRes.hasBistability);
    CHECK(bnglBifRes.hasSaddleNode);
    CHECK(bnglBifRes.toJSON().find("\"hasBistability\": true") != std::string::npos);

    // Hysteresis quantification on the bistable BNGL model
    const auto hyst = bng::analysis::BifurcationAnalyzer::quantifyHysteresis(bnglBifRes);
    CHECK(hyst.hasHysteresis);
    CHECK(hyst.windowWidth > 0.0);
    CHECK(hyst.loopArea > 0.0);
    CHECK(hyst.toJSON().find("\"hasHysteresis\": true") != std::string::npos);
}

TEST_CASE("BpslEvaluator verifies oscillators, adaptation, overshoot, monotonicity, and bounds", "[analysis][bpsl]") {
    std::vector<double> t(201);
    std::vector<double> osc(201), adapt(201), monoInc(201), monoDec(201);
    for (std::size_t i = 0; i < t.size(); ++i) {
        t[i] = 0.1 * static_cast<double>(i); // [0, 20]
        osc[i] = std::sin(t[i]);
        adapt[i] = 1.0 + 3.0 * t[i] * std::exp(-t[i]); // peak at t=1 (~2.10), returns to 1.0
        monoInc[i] = 1.0 - std::exp(-0.5 * t[i]);
        monoDec[i] = std::exp(-0.5 * t[i]);
    }
    std::unordered_map<std::string, std::vector<double>> obs = {
        {"Osc", osc}, {"Adapt", adapt}, {"Inc", monoInc}, {"Dec", monoDec}
    };

    const std::string spec = R"(
# Canonical BPSL checks
oscillates Osc 3
adaptation Adapt 0.5 0.05
overshoot Adapt 1.5
peak_between Adapt 0.5 1.5
steady_state Adapt 0.05
monotone_increasing Inc
monotone_decreasing Dec
bounds Inc 0 1
final_value Inc 0.9 1.05
initial_increase Adapt
)";
    const auto res = bng::analysis::BpslEvaluator::evaluateText(spec, t, obs);
    REQUIRE(res.details.size() == 10);
    CHECK(res.allSatisfied);
    CHECK(res.totalPenalty == Approx(0.0));
    CHECK(res.details[0].estimatedPeriod == Approx(2.0 * std::numbers::pi).epsilon(0.05));
    CHECK(res.details[0].estimatedAmplitude == Approx(1.0).epsilon(0.02));
    CHECK(res.toJSON().find("\"allSatisfied\": true") != std::string::npos);

    // Failing constraint check
    const auto failRes = bng::analysis::BpslEvaluator::evaluateText("no_oscillation Osc\n", t, obs);
    CHECK_FALSE(failRes.allSatisfied);
    CHECK(failRes.totalPenalty > 0.0);
}

TEST_CASE("BifurcationAnalyzer extracts 2D nullclines, fixed points, and rule attribution", "[analysis][nullclines]") {
    // 1) Bistable genetic toggle switch: dx/dt = 4/(1+y^2) - x, dy/dt = 4/(1+x^2) - y
    {
        auto toggleRhs = [](double x, double y) -> std::pair<double, double> {
            return {4.0 / (1.0 + y * y) - x, 4.0 / (1.0 + x * x) - y};
        };
        bng::analysis::NullclineOptions opts;
        opts.xMin = 0.0; opts.xMax = 5.0;
        opts.yMin = 0.0; opts.yMax = 5.0;
        opts.gridSize = 40;
        const auto nc = bng::analysis::BifurcationAnalyzer::computeNullclinesCustom(toggleRhs, opts, "X", "Y");
        CHECK(nc.xNullcline.size() > 10);
        CHECK(nc.yNullcline.size() > 10);
        REQUIRE(nc.fixedPoints.size() == 3);
        int nStable = 0, nSaddle = 0;
        for (const auto& fp : nc.fixedPoints) {
            if (fp.stability == "stable_node") ++nStable;
            if (fp.stability == "saddle") ++nSaddle;
        }
        CHECK(nStable == 2);
        CHECK(nSaddle == 1);
    }

    // 2) Brusselator above Hopf threshold (A=1, B=2.5 > 1+A^2=2): unique unstable spiral at (1, 2.5)
    {
        auto brusselator = [](double x, double y) -> std::pair<double, double> {
            const double A = 1.0, B = 2.5;
            return {A - (B + 1.0) * x + x * x * y, B * x - x * x * y};
        };
        bng::analysis::NullclineOptions opts;
        opts.xMin = 0.1; opts.xMax = 3.0;
        opts.yMin = 0.1; opts.yMax = 4.0;
        opts.gridSize = 40;
        const auto nc = bng::analysis::BifurcationAnalyzer::computeNullclinesCustom(brusselator, opts, "U", "V");
        REQUIRE(nc.fixedPoints.size() == 1);
        CHECK(nc.fixedPoints[0].x == Approx(1.0).margin(1e-5));
        CHECK(nc.fixedPoints[0].y == Approx(2.5).margin(1e-5));
        CHECK(nc.fixedPoints[0].stability == "unstable_spiral");
    }

    // 3) Rule-level bifurcation attribution on simple birth-death network
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k_prod 10.0
  k_deg 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 20.0
end seed species
begin reaction rules
  Prod: 0 -> A() k_prod
  Deg: A() -> 0 k_deg
end reaction rules
end model
)bngl");
        const auto attr = bng::analysis::BifurcationAnalyzer::attributeBifurcation(*model, net, {20.0});
        REQUIRE(attr.ruleContributions.size() == 2);
        CHECK(attr.baselineMaxRealEigenvalue == Approx(-0.5).margin(1e-5));
        // Degradation rule directly sets eigenvalue lambda = -k_deg => d(lambda)/d(scale) = -0.5
        CHECK_FALSE(attr.ruleContributions[0].ruleName.empty());
        CHECK(attr.ruleContributions[0].eigenvalueSensitivity == Approx(-0.5).margin(1e-3));
        CHECK(attr.ruleContributions[0].normalizedContribution == Approx(1.0).margin(1e-3));
    }
}

TEST_CASE("NetworkMetrics computes degree, components, centrality, PageRank, and clustering", "[analysis][metrics]") {
    // 4-node graph: triangle (0-1-2) + isolated bridge node 3 connected to 2
    const auto res = bng::analysis::NetworkMetrics::analyzeAdjacency(
        {"N0", "N1", "N2", "N3"},
        {{0, 1}, {1, 2}, {0, 2}, {2, 3}});
    CHECK(res.numNodes == 4);
    CHECK(res.numEdges == 4);
    CHECK(res.numConnectedComponents == 1);
    CHECK(res.diameter == 2);
    CHECK(res.centralityComputed);
    CHECK(res.nodes[0].clusteringCoefficient == Approx(1.0));
    CHECK(res.nodes[2].totalDegree == 3);
    CHECK(res.nodes[2].betweennessCentrality > res.nodes[0].betweennessCentrality);
    double prSum = 0.0;
    for (const auto& node : res.nodes) prSum += node.pageRank;
    CHECK(prSum == Approx(1.0).margin(1e-6));

    const std::string json = res.toJSON();
    CHECK(json.find("\"centralityComputed\": true") != std::string::npos);
    CHECK(json.find("\"betweenness\": [") != std::string::npos);
    CHECK(json.find("\"closeness\": [") != std::string::npos);
    CHECK(json.find("\"pagerank\": [") != std::string::npos);
    CHECK(json.find("\"localClustering\": [") != std::string::npos);
    CHECK(json.find("\"communityIds\": [") != std::string::npos);
}

TEST_CASE("NetworkMetrics serializes analytic per-node centralities on path, star, cycle, barbell, and BNGL networks", "[analysis][metrics]") {
    // 1. Path graph P4: 0 - 1 - 2 - 3
    {
        const auto undir = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"0", "1", "2", "3"}, {{0, 1}, {1, 2}, {2, 3}});
        REQUIRE(undir.centralityComputed);
        // Normalized undirected betweenness on P4: (0, 2/3, 2/3, 0)
        CHECK(undir.nodes[0].betweennessCentrality == Approx(0.0));
        CHECK(undir.nodes[1].betweennessCentrality == Approx(2.0 / 3.0).margin(1e-9));
        CHECK(undir.nodes[2].betweennessCentrality == Approx(2.0 / 3.0).margin(1e-9));
        CHECK(undir.nodes[3].betweennessCentrality == Approx(0.0));
        // Closeness on P4: endpoints 3/(1+2+3)=0.5, interior 3/(1+1+2)=0.75
        CHECK(undir.nodes[0].closenessCentrality == Approx(0.5).margin(1e-9));
        CHECK(undir.nodes[1].closenessCentrality == Approx(0.75).margin(1e-9));
        CHECK(undir.nodes[2].closenessCentrality == Approx(0.75).margin(1e-9));
        CHECK(undir.nodes[3].closenessCentrality == Approx(0.5).margin(1e-9));
        for (const auto& node : undir.nodes) {
            CHECK(node.clusteringCoefficient == Approx(0.0));
        }

        // Determinism check: identical JSON across repeated calls
        const auto undir2 = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"0", "1", "2", "3"}, {{0, 1}, {1, 2}, {2, 3}});
        CHECK(undir.toJSON() == undir2.toJSON());

        // Directed path 0 -> 1 -> 2 -> 3
        bng::analysis::NetworkMetricsOptions dirOpts;
        dirOpts.directed = true;
        const auto dir = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"0", "1", "2", "3"}, {{0, 1}, {1, 2}, {2, 3}}, dirOpts);
        REQUIRE(dir.centralityComputed);
        // Directed P4: node 1 lies on (0->2, 0->3) = 2 of 6 ordered pairs => 1/3
        // node 2 lies on (0->3, 1->3) = 2 of 6 ordered pairs => 1/3
        CHECK(dir.nodes[0].betweennessCentrality == Approx(0.0));
        CHECK(dir.nodes[1].betweennessCentrality == Approx(1.0 / 3.0).margin(1e-9));
        CHECK(dir.nodes[2].betweennessCentrality == Approx(1.0 / 3.0).margin(1e-9));
        CHECK(dir.nodes[3].betweennessCentrality == Approx(0.0));
        // Sink node 3 reaches 0 nodes => closeness 0; source 0 reaches 3 nodes at dist 1+2+3=6 => 0.5
        CHECK(dir.nodes[0].closenessCentrality == Approx(0.5).margin(1e-9));
        CHECK(dir.nodes[3].closenessCentrality == Approx(0.0));
        CHECK(dir.toJSON().find("\"directed\": true") != std::string::npos);
        CHECK(dir.toJSON().find("\"betweenness\": [") != std::string::npos);
    }

    // 2. Star graph S4: center 0 connected to 1, 2, 3
    {
        const auto star = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"C", "L1", "L2", "L3"}, {{0, 1}, {0, 2}, {0, 3}});
        CHECK(star.nodes[0].betweennessCentrality == Approx(1.0).margin(1e-9));
        CHECK(star.nodes[1].betweennessCentrality == Approx(0.0));
        CHECK(star.nodes[0].closenessCentrality == Approx(1.0).margin(1e-9));
        CHECK(star.nodes[1].closenessCentrality == Approx(0.6).margin(1e-9));
        CHECK(star.nodes[0].pageRank > star.nodes[1].pageRank);
    }

    // 3. Cycle graph C4: 0 - 1 - 2 - 3 - 0 (all nodes symmetric)
    {
        const auto cyc = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"0", "1", "2", "3"}, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
        for (std::size_t i = 0; i < 4; ++i) {
            CHECK(cyc.nodes[i].betweennessCentrality == Approx(1.0 / 6.0).margin(1e-9));
            CHECK(cyc.nodes[i].closenessCentrality == Approx(0.75).margin(1e-9));
            CHECK(cyc.nodes[i].pageRank == Approx(0.25).margin(1e-6));
            CHECK(cyc.nodes[i].clusteringCoefficient == Approx(0.0));
        }
    }

    // 4. Barbell graph: triangles {0,1,2} and {3,4,5} joined by bridge (2,3)
    {
        const auto bb = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"0", "1", "2", "3", "4", "5"},
            {{0, 1}, {1, 2}, {0, 2}, {2, 3}, {3, 4}, {4, 5}, {3, 5}});
        CHECK(bb.nodes[0].clusteringCoefficient == Approx(1.0).margin(1e-9));
        CHECK(bb.nodes[1].clusteringCoefficient == Approx(1.0).margin(1e-9));
        CHECK(bb.nodes[4].clusteringCoefficient == Approx(1.0).margin(1e-9));
        CHECK(bb.nodes[5].clusteringCoefficient == Approx(1.0).margin(1e-9));
        CHECK(bb.nodes[2].clusteringCoefficient == Approx(1.0 / 3.0).margin(1e-9));
        CHECK(bb.nodes[3].clusteringCoefficient == Approx(1.0 / 3.0).margin(1e-9));
        CHECK(bb.nodes[2].betweennessCentrality == Approx(bb.nodes[3].betweennessCentrality).margin(1e-9));
        CHECK(bb.nodes[2].betweennessCentrality > bb.nodes[0].betweennessCentrality);
        CHECK(bb.nodes[0].betweennessCentrality == Approx(0.0));
    }

    // 5. Edge cases: computeCentrality=false, maxCentralityNodes exceeded, empty graph
    {
        bng::analysis::NetworkMetricsOptions noCent;
        noCent.computeCentrality = false;
        const auto r = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"A", "B", "C"}, {{0, 1}, {1, 2}}, noCent);
        CHECK_FALSE(r.centralityComputed);
        const std::string j = r.toJSON();
        CHECK(j.find("\"centralityComputed\": false") != std::string::npos);
        CHECK(j.find("\"betweenness\"") == std::string::npos);
        CHECK(j.find("\"closeness\"") == std::string::npos);
        CHECK(j.find("\"pagerank\": [") != std::string::npos);
        CHECK(j.find("\"localClustering\": [") != std::string::npos);
        CHECK(j.find("\"communityIds\": [") != std::string::npos);

        bng::analysis::NetworkMetricsOptions smallMax;
        smallMax.maxCentralityNodes = 2;
        const auto r2 = bng::analysis::NetworkMetrics::analyzeAdjacency(
            {"A", "B", "C"}, {{0, 1}, {1, 2}}, smallMax);
        CHECK_FALSE(r2.centralityComputed);
        CHECK(r2.toJSON().find("\"betweenness\"") == std::string::npos);

        const auto empty = bng::analysis::NetworkMetrics::analyzeAdjacency({}, {});
        CHECK(empty.numNodes == 0);
        CHECK(empty.toJSON().find("\"pagerank\": []") != std::string::npos);
    }

    // 6. GeneratedNetwork::analyze serialization
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
)bngl");
        const auto netRes = bng::analysis::NetworkMetrics::analyze(net);
        CHECK(netRes.numNodes == 3);
        CHECK(netRes.centralityComputed);
        const std::string netJson = netRes.toJSON();
        CHECK(netJson.find("\"betweenness\": [") != std::string::npos);
        CHECK(netJson.find("\"closeness\": [") != std::string::npos);
        CHECK(netJson.find("\"pagerank\": [") != std::string::npos);
        CHECK(netJson.find("\"localClustering\": [") != std::string::npos);
        CHECK(netJson.find("\"communityIds\": [") != std::string::npos);
    }
}

TEST_CASE("FirstPassageTime matches analytic exponential hitting-time law and ReactionInformationTheory analyzes coupled chains", "[analysis][fpt]") {
    // 1) Pure single-molecule conversion A -> B at rate k = 0.5:
    // Hitting time for B >= 1 is exact Exp(k): mean = 1/k = 2.0, median = ln(2)/k ~= 1.386
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
)bngl");
        bng::analysis::FirstPassageTimeOptions opts;
        opts.observableName = "B_obs";
        opts.threshold = 1.0;
        opts.comparison = ">=";
        opts.tMax = 50.0;
        opts.numTrajectories = 1000;
        opts.seed = 12345;
        const auto fpt = bng::analysis::FirstPassageTime::analyze(*model, net, opts);
        CHECK(fpt.absorbedFraction == Approx(1.0).margin(1e-3));
        CHECK(fpt.mean == Approx(2.0).epsilon(0.1));
        CHECK(fpt.median == Approx(std::log(2.0) / 0.5).epsilon(0.15));
        CHECK(fpt.survivalTimes.size() == opts.survivalCurvePoints);
        CHECK(fpt.toJSON().find("\"absorbedFraction\"") != std::string::npos);

        // Deterministic seed reproducibility
        const auto fpt2 = bng::analysis::FirstPassageTime::analyze(*model, net, opts);
        CHECK(fpt.mean == fpt2.mean);
        CHECK(fpt.median == fpt2.median);
    }

    // 2) Reaction information theory on coupled birth-death chain 0 -> A -> B -> 0
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k_prod 5.0
  k_conv 1.0
  k_deg  1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5
  B() 5
end seed species
begin reaction rules
  Prod: 0 -> A() k_prod
  Conv: A() -> B() k_conv
  Deg:  B() -> 0 k_deg
end reaction rules
end model
)bngl");
        bng::analysis::ReactionInfoOptions riOpts;
        riOpts.tEnd = 100.0;
        riOpts.numTimeBins = 64;
        riOpts.seed = 77;
        const auto ri = bng::analysis::FirstPassageTime::analyzeReactionInformation(*model, net, riOpts);
        CHECK(ri.totalEvents > 500);
        CHECK(ri.channelNames.size() == 3);
        CHECK(ri.pianoRollBins.size() == 3);
        CHECK(ri.meanInterEventTime[0] > 0.0);
        // Poisson source (0 -> A) has inter-event CV ~= 1.0
        CHECK(ri.interEventCv[0] == Approx(1.0).epsilon(0.2));
        CHECK(ri.toJSON().find("\"infoTheory\"") != std::string::npos);
    }
}

TEST_CASE("FirstPassageTime homodimer propensity has exact statFactor and JSON includes survival curve and pianoRollBins", "[analysis][fpt]") {
    // Homodimer A + A -> B with rate k=0.5, starting with A=2:
    // Exact propensity = 0.5 * k * 2 * (2 - 1) = k = 0.5, so exact E[T] = 1 / 0.5 = 2.0
    // (double-dividing by 0.5 would erroneously give E[T] = 4.0).
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k 0.5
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
  Molecules B_obs B()
end observables
begin reaction rules
  Dimerize: A() + A() -> B() k
end reaction rules
end model
)bngl");

    bng::analysis::FirstPassageTimeOptions opts;
    opts.observableName = "B_obs";
    opts.threshold = 1.0;
    opts.comparison = ">=";
    opts.numTrajectories = 800;
    opts.tMax = 50.0;
    opts.seed = 777;
    const auto fpt = bng::analysis::FirstPassageTime::analyze(*model, net, opts);
    CHECK(fpt.absorbedFraction > 0.99);
    CHECK(fpt.mean == Approx(2.0).margin(0.2));
    const std::string fptJson = fpt.toJSON();
    CHECK(fptJson.find("\"survivalTimes\"") != std::string::npos);
    CHECK(fptJson.find("\"survivalProbabilities\"") != std::string::npos);

    bng::analysis::ReactionInfoOptions riOpts;
    riOpts.tEnd = 10.0;
    riOpts.numTimeBins = 8;
    riOpts.seed = 42;
    const auto ri = bng::analysis::FirstPassageTime::analyzeReactionInformation(*model, net, riOpts);
    CHECK(ri.toJSON().find("\"pianoRollBins\"") != std::string::npos);
}

TEST_CASE("NcaAnalyzer recovers analytic 1-compartment PK metrics", "[analysis][nca]") {
    const double C0 = 100.0;
    const double k = 0.25;
    const double dose = 1000.0;
    std::vector<double> t, c;
    for (int i = 0; i <= 40; ++i) {
        const double ti = 0.5 * static_cast<double>(i);
        t.push_back(ti);
        c.push_back(C0 * std::exp(-k * ti));
    }
    bng::analysis::NcaOptions opts;
    opts.dose = dose;
    opts.mic = 50.0;
    const auto nca = bng::analysis::NcaAnalyzer::analyze(t, c, opts);
    CHECK(nca.cmax == Approx(100.0));
    CHECK(nca.tmax == Approx(0.0));
    CHECK(nca.terminalPhaseValid);
    CHECK(nca.lambdaZ == Approx(k).epsilon(1e-4));
    CHECK(nca.tHalf == Approx(std::log(2.0) / k).epsilon(1e-4));
    CHECK(nca.auc0Inf == Approx(C0 / k).epsilon(0.01));
    CHECK(nca.clF == Approx(dose / (C0 / k)).epsilon(0.01));
    CHECK(nca.mrt == Approx(1.0 / k).epsilon(0.02));
    CHECK(nca.timeAboveMic == Approx(std::log(2.0) / k).epsilon(0.05));
}

TEST_CASE("ParameterEstimation outer-loop sweeps: Levenberg-Marquardt, Multi-Start, and BNGL Sobol", "[analysis][outer_loops]") {
    // 1) Bounded Levenberg-Marquardt recovery of exponential decay y(t) = A * exp(-k * t)
    {
        const double trueA = 80.0, trueK = 0.35;
        const std::vector<double> ts = {0.0, 1.0, 2.0, 4.0, 8.0};
        auto residualFn = [&](const std::vector<double>& p) {
            std::vector<double> r(ts.size());
            for (std::size_t i = 0; i < ts.size(); ++i) {
                r[i] = p[0] * std::exp(-p[1] * ts[i]) - trueA * std::exp(-trueK * ts[i]);
            }
            return r;
        };
        const auto lm = bng::analysis::ParameterEstimation::levenbergMarquardt(
            residualFn, {50.0, 0.8}, {1.0, 0.01}, {200.0, 5.0});
        CHECK(lm.converged);
        CHECK(lm.bestParams[0] == Approx(trueA).margin(1e-4));
        CHECK(lm.bestParams[1] == Approx(trueK).margin(1e-4));
        CHECK(lm.bestCost < 1e-8);
    }

    // 2) Deterministic Multi-Start optimization with L2 regularization
    {
        auto bowl = [](const std::vector<double>& p) {
            return (p[0] - 2.0) * (p[0] - 2.0) + (p[1] - 3.0) * (p[1] - 3.0);
        };
        bng::analysis::MultiStartOptions msOpts;
        msOpts.numStarts = 6;
        msOpts.seed = 99;
        msOpts.logSpace = true;
        const auto ms1 = bng::analysis::ParameterEstimation::multiStartOptimize(
            bowl, {0.1, 0.1}, {10.0, 10.0}, msOpts);
        const auto ms2 = bng::analysis::ParameterEstimation::multiStartOptimize(
            bowl, {0.1, 0.1}, {10.0, 10.0}, msOpts);
        CHECK(ms1.bestParams[0] == Approx(2.0).margin(1e-3));
        CHECK(ms1.bestParams[1] == Approx(3.0).margin(1e-3));
        CHECK(ms1.bestCost == ms2.bestCost); // deterministic seed
    }

    // 3) Native BNGL Sobol global sensitivity reusing one compiled model & network
    {
        auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k_prod 5.0
  k_deg  0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() k_prod
  A() -> 0 k_deg
end reaction rules
end model
)bngl");
        bng::analysis::SobolOptions sOpts;
        sOpts.baseSamples = 64;
        sOpts.numBootstrap = 50;
        sOpts.seed = 42;
        const auto sobol = bng::analysis::ParameterEstimation::sobolAnalyzeBngl(
            *model, net, {"k_prod", "k_deg"}, {1.0, 0.2}, {10.0, 1.0}, "A_obs", 5.0, sOpts);
        REQUIRE(sobol.s1.size() == 2);
        REQUIRE(sobol.sT.size() == 2);
        CHECK(sobol.s1[0] > 0.1);
        CHECK(sobol.s1[1] > 0.1);
        CHECK(sobol.sT[0] >= sobol.s1[0] - 0.1);
        CHECK(sobol.sT[1] >= sobol.s1[1] - 0.1);
        CHECK(sobol.outputVariance > 0.0);
    }
}

TEST_CASE("sobolAnalyzeBngl refreshes seed species parameters and multiStartOptimize covers off-diagonal minima", "[analysis][outer_loops]") {
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  A0 50.0
  k  0.2
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k
end reaction rules
end model
)bngl");

    bng::analysis::SobolOptions sobOpts;
    sobOpts.baseSamples = 64;
    sobOpts.numBootstrap = 20;
    const auto res = bng::analysis::ParameterEstimation::sobolAnalyzeBngl(
        *model, net, {"A0", "k"}, {10.0, 0.1}, {100.0, 0.5}, "A_obs", 1.0, sobOpts);
    REQUIRE(res.s1.size() == 2);
    // A(1) = A0 * exp(-k): A0 varies 10x so it dominates variance (would be 0.0 if seeds weren't refreshed!)
    CHECK(res.s1[0] > 0.5);
    CHECK(res.sT[0] > 0.5);
    CHECK(res.sT[1] > 0.02);

    // Multi-start off-diagonal minimum at (0.1, 0.9) in [0,1]^2
    bng::analysis::MultiStartOptions msOpts;
    msOpts.numStarts = 12;
    msOpts.seed = 99;
    const auto ms = bng::analysis::ParameterEstimation::multiStartOptimize(
        [](const std::vector<double>& x) {
            return (x[0] - 0.1) * (x[0] - 0.1) + (x[1] - 0.9) * (x[1] - 0.9);
        },
        {0.0, 0.0}, {1.0, 1.0}, msOpts);
    CHECK(ms.bestCost < 1e-4);
    CHECK(ms.bestParams[0] == Approx(0.1).margin(1e-2));
    CHECK(ms.bestParams[1] == Approx(0.9).margin(1e-2));
}

TEST_CASE("ParameterEstimation: Nelder-Mead, DE, Profile Likelihood, ABC-SMC, Sobol Ishigami, and Temporal Info Theory", "[analysis][estimation]") {
    // 1) Synthetic BNGL ODE parameter recovery with Nelder-Mead and DE
    auto [model, net] = buildNetwork(R"bngl(
begin model
begin parameters
  k1 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  R1: A() -> 0 k1
end reaction rules
end model
)bngl");

    std::vector<double> times = {0.0, 1.0, 2.0, 4.0, 6.0, 8.0};
    bng::analysis::DenseMatrix obsData(times.size(), 1);
    const double kTrue = 0.35;
    for (std::size_t i = 0; i < times.size(); ++i) {
        obsData(i, 0) = 100.0 * std::exp(-kTrue * times[i]);
    }
    const auto sseFn = bng::analysis::ParameterEstimation::makeBnglSseObjective(
        *model, net, {"k1"}, {"A_obs"}, times, obsData);

    const auto nmRes = bng::analysis::ParameterEstimation::nelderMead(
        sseFn, {0.8}, {0.01}, {5.0});
    CHECK(nmRes.bestParams[0] == Approx(kTrue).margin(1e-3));

    const auto deRes = bng::analysis::ParameterEstimation::differentialEvolution(
        sseFn, {0.01}, {2.0});
    CHECK(deRes.bestParams[0] == Approx(kTrue).margin(1e-3));

    // 2) Profile likelihood: theta[0] identifiable, theta[1] structurally unidentifiable
    const auto profRes = bng::analysis::ParameterEstimation::profileLikelihood(
        [](const std::vector<double>& p) {
            return (p[0] - 2.0) * (p[0] - 2.0) / 0.04;
        },
        {2.0, 1.0}, {0.0, 0.0}, {4.0, 4.0}, {"theta1", "dummy"});
    CHECK(profRes.profiles[0].identifiability == "IDENTIFIABLE");
    CHECK(profRes.profiles[1].identifiability == "STRUCTURALLY_UNIDENTIFIABLE");

    // 3) ABC-SMC
    const auto abcRes = bng::analysis::ParameterEstimation::abcSmc(
        [](const std::vector<double>& p) { return std::abs(p[0] - 1.5); },
        {0.0}, {3.0});
    CHECK(abcRes.posteriorMean[0] == Approx(1.5).margin(0.15));

    // Zero-width parameter bounds + bounded proposal attempts under impossible threshold
    {
        bng::analysis::AbcSmcOptions zwOpts;
        zwOpts.numParticles = 16;
        zwOpts.maxPopulations = 3;
        zwOpts.maxEvaluationsPerPop = 64;
        const auto zwRes = bng::analysis::ParameterEstimation::abcSmc(
            [](const std::vector<double>& p) { return std::abs(p[0] - p[1]); },
            {0.0, 1.5}, {3.0, 1.5}, zwOpts);
        REQUIRE(zwRes.posteriorMean.size() == 2);
        CHECK(std::isfinite(zwRes.posteriorMean[0]));
        CHECK(zwRes.posteriorMean[1] == Approx(1.5).margin(1e-12));
        for (double w : zwRes.weights) {
            CHECK(std::isfinite(w));
            CHECK(w >= 0.0);
        }
    }

    // 4) Sobol Sensitivity on analytical Ishigami function (exact S1 = {0.3139, 0.4424, 0}, ST = {0.5576, 0.4424, 0.2437})
    constexpr double kPi = 3.14159265358979323846;
    bng::analysis::SobolOptions sobOpts;
    sobOpts.baseSamples = 1024;
    sobOpts.numBootstrap = 100;
    const auto sobRes = bng::analysis::ParameterEstimation::sobolAnalyze(
        [](const std::vector<double>& x) {
            const double s1 = std::sin(x[0]);
            const double s2 = std::sin(x[1]);
            return s1 + 7.0 * s2 * s2 + 0.1 * std::pow(x[2], 4) * s1;
        },
        {-kPi, -kPi, -kPi}, {kPi, kPi, kPi}, {"x1", "x2", "x3"}, sobOpts);
    CHECK(sobRes.s1[0] == Approx(0.3139).margin(0.06));
    CHECK(sobRes.s1[1] == Approx(0.4424).margin(0.06));
    CHECK(sobRes.s1[2] == Approx(0.0).margin(0.05));
    CHECK(sobRes.sT[0] == Approx(0.5576).margin(0.07));
    CHECK(sobRes.sT[1] == Approx(0.4424).margin(0.07));
    CHECK(sobRes.sT[2] == Approx(0.2437).margin(0.07));

    // 5) Temporal Information Theory: directional lag Y[t+1] = X[t] + synchronized oscillators
    std::vector<bng::analysis::FiringEvent> events;
    bng::analysis::DenseMatrix series(128, 2, 0.0);
    for (std::size_t t = 0; t < 128; ++t) {
        const double val = std::sin(0.25 * static_cast<double>(t));
        series(t, 0) = val;
        series(t, 1) = (t > 0) ? series(t - 1, 0) : 0.0;
        if (val > 0.0) events.push_back({static_cast<double>(t), 0});
    }
    const auto tiRes = bng::analysis::ParameterEstimation::analyzeTimeSeriesMatrix(series, {"X", "Y"});
    CHECK(tiRes.mutualInformationBits(0, 1) > 0.3);
    CHECK(tiRes.transferEntropyBits(0, 1) > tiRes.transferEntropyBits(1, 0));
    CHECK(tiRes.phaseLockingValue(0, 1) > 0.9);

    const auto logTi = bng::analysis::ParameterEstimation::analyzeFiringLog(events, {"R0", "R1"}, 0.0, 128.0);
    CHECK(logTi.numChannels == 2);
}

TEST_CASE("SymbolLiveness handles numbered lines, begin-header comments, continuations, and rule compartments", "[compile][liveness]") {
    const std::string src = R"bngl(
begin model
begin parameters # header comment
  1 k_live 0.2
  2 k_dead 9.9
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
end compartments
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  @EC:A(s~u) 50
end seed species
begin reaction rules # rules comment
  R_dead: @EC:A(s~p) -> \
    @PM:A(s~p) k_live
  R_live: @EC:A(s~u) -> 0 k_live
end reaction rules
end model
)bngl";

    auto [model, net] = buildNetwork(src);
    const auto rep = bng::compile::SymbolLiveness::analyze(*model, &net);
    CHECK(rep.liveCompartments.count("EC") == 1);
    CHECK(rep.liveCompartments.count("PM") == 1);
    CHECK(rep.unusedCompartments.empty());
    REQUIRE(rep.unusedParameters.size() == 1);
    CHECK(rep.unusedParameters[0] == "k_dead");
    REQUIRE(rep.deadRules.size() == 1);
    CHECK(rep.deadRules[0].ruleIndex == 0);

    bng::compile::PruneOptions popts;
    popts.pruneDeadRules = true;
    const std::string pruned = bng::compile::SymbolLiveness::pruneBngl(src, popts, &net);
    CHECK(pruned.find("k_dead") == std::string::npos);
    CHECK(pruned.find("R_dead") == std::string::npos);
    CHECK(pruned.find("R_live") != std::string::npos);
    // Pruned source must still parse and produce the exact same live reaction
    auto [pModel, pNet] = buildNetwork(pruned);
    CHECK(pModel->getReactionRules().size() == 1);
    CHECK(pNet.reactions.size() == net.reactions.size());
}

TEST_CASE("ResidualAnalyzer handles non-uniform times, exact metrics, skewness, and fit categories", "[analysis][residuals]") {
    // Non-uniform simulation grid: y(t) = 10 + 2*t exactly piecewise-linear
    const std::vector<double> simTimes = {0.0, 1.0, 4.0, 10.0};
    const std::map<std::string, std::vector<double>> simObs = {
        {"A", {10.0, 12.0, 18.0, 30.0}},
        {"B", {100.0, 90.0, 60.0, 0.0}},
    };

    // Exact match on non-uniform query times (including interior points 2.5 and 7.0)
    const std::vector<bng::analysis::ExperimentalTimePoint> exactExp = {
        {0.0, {{"A", 10.0}, {"B", 100.0}}},
        {2.5, {{"A", 15.0}, {"B", 75.0}}},
        {7.0, {{"A", 24.0}, {"B", 30.0}}},
    };
    const auto exactRes = bng::analysis::ResidualAnalyzer::analyze(simTimes, simObs, exactExp);
    CHECK(exactRes.overall.nPoints == 6);
    CHECK(exactRes.overall.sse == Approx(0.0).margin(1e-12));
    CHECK(exactRes.overall.rmse == Approx(0.0).margin(1e-12));
    CHECK(exactRes.byObservable.at("A").statistics.rSquared == Approx(1.0).margin(1e-12));
    CHECK(exactRes.byObservable.at("B").statistics.rSquared == Approx(1.0).margin(1e-12));
    CHECK(exactRes.diagnostics.skewness == Approx(0.0).margin(1e-12));
    CHECK(exactRes.interpretation.find("Good fit") != std::string::npos);

    // Known nonzero residuals with strong positive skew (one large outlier)
    const std::vector<bng::analysis::ExperimentalTimePoint> skewedExp = {
        {0.0, {{"A", 10.0}}},
        {1.0, {{"A", 12.0}}},
        {2.0, {{"A", 14.0}}},
        {3.0, {{"A", 16.0}}},
        {4.0, {{"A", 38.0}}}, // residual = +20 vs four 0s -> skewness > 1
    };
    const auto skewedRes = bng::analysis::ResidualAnalyzer::analyze(simTimes, simObs, skewedExp);
    CHECK(skewedRes.overall.nPoints == 5);
    CHECK(skewedRes.overall.sse == Approx(400.0).margin(1e-10));
    CHECK(skewedRes.overall.rmse == Approx(std::sqrt(80.0)).margin(1e-10));
    CHECK(skewedRes.diagnostics.skewness > 1.0);
    CHECK(skewedRes.diagnostics.normalityHint.find("highly skewed") != std::string::npos);
    CHECK(skewedRes.interpretation.find("Moderate fit") != std::string::npos);

    // Guard ssTot == 0 -> r_squared == 0.0
    const std::vector<bng::analysis::ExperimentalTimePoint> flatExp = {
        {0.0, {{"A", 10.0}}},
        {1.0, {{"A", 10.0}}},
    };
    const auto flatRes = bng::analysis::ResidualAnalyzer::analyze(simTimes, simObs, flatExp);
    CHECK(flatRes.byObservable.at("A").statistics.rSquared == Approx(0.0).margin(1e-12));

    // JSON serialization contains expected keys
    const std::string jsonOut = exactRes.toJSON();
    CHECK(jsonOut.find("\"by_observable\"") != std::string::npos);
    CHECK(jsonOut.find("\"r_squared\"") != std::string::npos);
    CHECK(jsonOut.find("\"normality_hint\"") != std::string::npos);
}

TEST_CASE("ParameterEstimation posteriorPredictive produces nested credible bands for ODE and SSA", "[analysis][posterior_predictive]") {
    const std::string decayBngl = R"bngl(
begin model
begin parameters
  k1 0.25
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k1
end reaction rules
end model
)bngl";

    auto [model, net] = buildNetwork(decayBngl);

    // Weighted particles concentrated around k1 = 0.2..0.4
    const std::vector<std::string> pnames = {"k1"};
    const std::vector<std::vector<double>> particles = {
        {0.10}, {0.20}, {0.30}, {0.40}, {0.50}
    };
    const std::vector<double> weights = {0.05, 0.20, 0.50, 0.20, 0.05};

    // Deterministic systematic resampling
    const auto idx1 = bng::analysis::ParameterEstimation::systematicResample(weights, 25, 99);
    const auto idx2 = bng::analysis::ParameterEstimation::systematicResample(weights, 25, 99);
    REQUIRE(idx1 == idx2);
    REQUIRE(idx1.size() == 25);

    // ODE posterior predictive
    bng::analysis::PosteriorPredictiveOptions opts;
    opts.nSamples = 25;
    opts.tEnd = 4.0;
    opts.nSteps = 8;
    opts.credibleLevels = {0.5, 0.9, 0.95};
    opts.method = "ode";
    opts.seed = 12345;
    opts.keepTrajectories = true;

    const auto ppc = bng::analysis::ParameterEstimation::posteriorPredictive(
        *model, net, pnames, particles, weights, opts);
    CHECK(ppc.nSuccessful == 25);
    CHECK(ppc.nFailed == 0);
    REQUIRE(ppc.times.size() == 9);
    REQUIRE(ppc.observables.count("A_obs") == 1);
    const auto& pred = ppc.observables.at("A_obs");
    REQUIRE(pred.trajectories.size() == 25);
    REQUIRE(pred.bands.size() == 3);
    // Nested credible bands at t_end: 95% lower <= 90% lower <= 50% lower <= median <= 50% upper <= 90% upper <= 95% upper
    const std::size_t last = ppc.times.size() - 1;
    CHECK(pred.bands[2].lower[last] <= pred.bands[1].lower[last] + 1e-12);
    CHECK(pred.bands[1].lower[last] <= pred.bands[0].lower[last] + 1e-12);
    CHECK(pred.bands[0].lower[last] <= pred.median[last] + 1e-12);
    CHECK(pred.median[last] <= pred.bands[0].upper[last] + 1e-12);
    CHECK(pred.bands[0].upper[last] <= pred.bands[1].upper[last] + 1e-12);
    CHECK(pred.bands[1].upper[last] <= pred.bands[2].upper[last] + 1e-12);
    // Original model parameter must be restored
    CHECK(model->getParameters().evaluate("k1") == Approx(0.25).margin(1e-12));

    // SSA posterior predictive with replicates
    bng::analysis::PosteriorPredictiveOptions ssaOpts;
    ssaOpts.nSamples = 6;
    ssaOpts.tEnd = 2.0;
    ssaOpts.nSteps = 4;
    ssaOpts.method = "ssa";
    ssaOpts.ssaReplicates = 2;
    ssaOpts.seed = 777;
    const auto ssaPpc = bng::analysis::ParameterEstimation::posteriorPredictive(
        *model, net, pnames, particles, weights, ssaOpts);
    CHECK(ssaPpc.nSuccessful == 12);
    CHECK(ssaPpc.nFailed == 0);
    const std::string ppcJson = ssaPpc.toJSON();
    CHECK(ppcJson.find("\"bands\"") != std::string::npos);
    CHECK(ppcJson.find("\"n_successful\":12") != std::string::npos);
}

TEST_CASE("StaticValidator checkMassBalance detects rule and expanded-reaction molecule imbalances", "[compile][mass_balance]") {
    // 1. Balanced model -> zero issues
    const std::string balanced = R"bngl(
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin reaction rules
  Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
)bngl";
    {
        auto [model, net] = buildNetwork(balanced);
        const auto issues = bng::compile::StaticValidator::checkMassBalance(
            *model, &net.species, &net.reactions);
        CHECK(issues.empty());
    }

    // 2. Synthesis/degradation + whole-species complex deletion reveals hidden B destruction in expanded reaction
    const std::string imbalanced = R"bngl(
begin model
begin parameters
  kf 0.1
  kdeg 0.05
  ksyn 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin reaction rules
  Bind: A(b) + B(a) -> A(b!1).B(a!1) kf
  SynthB: 0 -> B(a) ksyn
  DegA: A() -> 0 kdeg
end reaction rules
end model
)bngl";
    {
        auto [model, net] = buildNetwork(imbalanced);
        const auto ruleOnly = bng::compile::StaticValidator::checkMassBalance(*model);
        REQUIRE(ruleOnly.size() == 2);
        CHECK(ruleOnly[0].ruleName == "SynthB");
        CHECK(ruleOnly[0].deltas.at("B") == 1);
        CHECK(ruleOnly[0].issue.find("B: 0 -> 1 (+1)") != std::string::npos);
        CHECK(ruleOnly[1].ruleName == "DegA");
        CHECK(ruleOnly[1].deltas.at("A") == -1);
        CHECK(ruleOnly[1].issue.find("A: 1 -> 0 (-1)") != std::string::npos);

        const auto withExpanded = bng::compile::StaticValidator::checkMassBalance(
            *model, &net.species, &net.reactions);
        bool sawComplexDeletion = false;
        for (const auto& iss : withExpanded) {
            if (iss.source == "reaction" &&
                iss.deltas.count("A") && iss.deltas.at("A") == -1 &&
                iss.deltas.count("B") && iss.deltas.at("B") == -1) {
                sawComplexDeletion = true;
            }
        }
        CHECK(sawComplexDeletion);
    }
}

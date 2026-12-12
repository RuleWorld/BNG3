#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>
#include <fstream>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "io/BnglWriter.hpp"
#include "io/NetWriter.hpp"
#include "io/SbmlMultiWriter.hpp"
#include "io/SbmlReader.hpp"
#include "io/SbmlUnitWriter.hpp"
#include "io/SbmlWriter.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "compile/CompiledModel.hpp"
#include "compile/Document.hpp"
#include "compile/energy/DrivenEnergy.hpp"
#include "nfsim/NFcore/compartment.hh"
#include "nfsim/NFinput/NFinput.hh"
#include "parser/BNGAstVisitor.hpp"

namespace {

const auto unitModel = [] {
    return bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = litre
    unit per_s = second^-1
  end units
  begin parameters
    KD = 100 [nM]
    koff = 0.02 [per_s]
  end parameters
  begin compartments
    cyto 3 1 [fL]
  end compartments
  begin seed species
    A()@cyto 10 [molecule]
  end seed species
end model
)BNGL");
};

const auto l2UnitModel = [] {
    return bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    timeUnits = bng_minute
    substanceUnits = item
    volumeUnits = litre
    extentUnits = item
    unit bng_minute = 60 * second
  end units
  begin molecule types
    A()
  end molecule types
  begin compartments
    cyto 3 1 [fL]
  end compartments
  begin parameters
    koff = 0.02 [second^-1]
  end parameters
  begin seed species
    A()@cyto 10 [molecule]
  end seed species
end model
)BNGL");
};

std::string startTag(const std::string& xml, const std::string& opening) {
    const auto begin = xml.find(opening);
    if (begin == std::string::npos) return {};
    const auto end = xml.find('>', begin);
    if (end == std::string::npos) return {};
    return xml.substr(begin, end - begin + 1);
}

std::string attributeValue(const std::string& tag, const std::string& name) {
    const auto marker = name + "=\"";
    const auto begin = tag.find(marker);
    if (begin == std::string::npos) return {};
    const auto valueBegin = begin + marker.size();
    const auto end = tag.find('"', valueBegin);
    return end == std::string::npos ? std::string{} :
        tag.substr(valueBegin, end - valueBegin);
}

} // namespace

TEST_CASE("SBML Core writer emits compatible unit definitions and attributes") {
    const auto model = unitModel();
    REQUIRE(model != nullptr);

    const auto xml = bng::io::SbmlWriter::write(*model, nullptr);
    CHECK(xml.find("timeUnits=\"second\"") != std::string::npos);
    CHECK(xml.find("substanceUnits=\"item\"") != std::string::npos);
    CHECK(xml.find("id=\"nM\"") != std::string::npos);
    CHECK(xml.find("kind=\"mole\"") != std::string::npos);
    CHECK(xml.find("units=\"nM\"") != std::string::npos);
    CHECK(xml.find("units=\"per_s\"") != std::string::npos);
    CHECK(xml.find("units=\"fL\"") != std::string::npos);
    CHECK(xml.find("kind=\"second\" exponent=\"-1\" multiplier=\"1\" scale=\"0\"") != std::string::npos);
    CHECK(xml.find("initialAmount=\"10\"") != std::string::npos);
}

TEST_CASE("SBML-Multi reuses Core units without a second unit system") {
    const auto model = unitModel();
    REQUIRE(model != nullptr);

    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    CHECK(xml.find("xmlns:multi=") != std::string::npos);
    CHECK(xml.find("id=\"nM\"") != std::string::npos);
    CHECK(xml.find("units=\"nM\"") != std::string::npos);
    CHECK(xml.find("units=\"fL\"") != std::string::npos);
    CHECK(xml.find("multi:units") == std::string::npos);
}

TEST_CASE("SBML writers omit empty parameter lists") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  begin molecule types
    A()
  end molecule types
  begin seed species
    A() 1
  end seed species
end model
)BNGL");
    REQUIRE(model != nullptr);

    const auto core = bng::io::SbmlWriter::write(*model, nullptr);
    const auto multi = bng::io::SbmlMultiWriter::write(*model);
    CHECK(core.find("<listOfParameters>") == std::string::npos);
    CHECK(multi.find("<listOfParameters>") == std::string::npos);
}

TEST_CASE("SBML Core declares the implicit compartment alongside named compartments") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  begin compartments
    cell 3 2
  end compartments
  begin molecule types
    A()
    U()
  end molecule types
  begin seed species
    @cell:A() 8
    U() 3
  end seed species
end model
)BNGL");
    REQUIRE(model != nullptr);
    bool exportNetwork = false;
    SECTION("seed species") {}
    SECTION("generated species") { exportNetwork = true; }
    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    const auto xml = bng::io::SbmlWriter::write(*model, exportNetwork ? &network : nullptr);
    const auto implicit = startTag(xml, "<compartment id=\"default\"");
    REQUIRE_FALSE(implicit.empty());
    CHECK(attributeValue(implicit, "size") == "1");
    CHECK(xml.find("compartment=\"default\"") != std::string::npos);
}

TEST_CASE("SBML-Multi rejects unit-aware reaction rates it cannot convert") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = fL
    unit per_s = second^-1
  end units
  begin parameters
    k = 1 [per_s]
  end parameters
  begin molecule types
    A()
  end molecule types
  begin compartments
    cell 3 1 [fL]
  end compartments
  begin seed species
    A()@cell 1 [M]
  end seed species
  begin reaction rules
    A() -> 0 k
  end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);

    CHECK_THROWS_WITH(
        bng::io::SbmlMultiWriter::write(*model),
        Catch::Matchers::ContainsSubstring("cannot preserve unit-aware reaction-rule rates"));
}

TEST_CASE("SBML species export uses the standard substanceUnits attribute") {
    const auto model = unitModel();
    REQUIRE(model != nullptr);

    const auto core = bng::io::SbmlWriter::write(*model, nullptr);
    const auto multi = bng::io::SbmlMultiWriter::write(*model);
    const auto coreSpecies = startTag(core, "<species id=\"S1\"");
    const auto multiSpecies = startTag(multi, "<species id=\"S1\"");
    REQUIRE_FALSE(coreSpecies.empty());
    REQUIRE_FALSE(multiSpecies.empty());
    CHECK(coreSpecies.find(" substanceUnits=\"item\"") != std::string::npos);
    CHECK(coreSpecies.find(" units=\"") == std::string::npos);
    CHECK(multiSpecies.find(" substanceUnits=\"item\"") != std::string::npos);
    CHECK(multiSpecies.find(" units=\"") == std::string::npos);

    const auto concentrationModel = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = fL
    unit per_s = second^-1
  end units
  begin parameters
    k = 1 [per_s]
  end parameters
  begin molecule types
    A()
  end molecule types
  begin compartments
    cell 3 1 [fL]
  end compartments
  begin seed species
    A()@cell 1 [M]
  end seed species
end model
)BNGL");
    REQUIRE(concentrationModel != nullptr);
    const auto concentrationCore = bng::io::SbmlWriter::write(*concentrationModel, nullptr);
    const auto concentrationMulti = bng::io::SbmlMultiWriter::write(*concentrationModel);
    for (const auto* xml : {&concentrationCore, &concentrationMulti}) {
        const auto species = startTag(*xml, "<species id=\"S1\"");
        REQUIRE_FALSE(species.empty());
        CHECK(species.find("substanceUnits=\"item\"") != std::string::npos);
        CHECK(species.find("initialConcentration=") == std::string::npos);
        CHECK(std::stod(attributeValue(species, "initialAmount")) ==
              Catch::Approx(6.02214076e8).epsilon(1e-12));
    }
}

TEST_CASE("SBML L2V3 carries model unit defaults in reserved unit definitions") {
    const auto model = l2UnitModel();
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    const auto xml = bng::io::SbmlWriter::write(*model, nullptr, options);
    const auto modelTag = startTag(xml, "<model ");
    const auto species = startTag(xml, "<species id=\"S1\"");
    REQUIRE_FALSE(modelTag.empty());
    REQUIRE_FALSE(species.empty());
    CHECK(modelTag.find("timeUnits=") == std::string::npos);
    CHECK(modelTag.find("substanceUnits=") == std::string::npos);
    CHECK(xml.find("<unitDefinition id=\"time\">") != std::string::npos);
    CHECK(xml.find("<unitDefinition id=\"volume\">") != std::string::npos);
    CHECK(xml.find("kind=\"dimensionless\" exponent=\"1\" multiplier=\"60\"") !=
          std::string::npos);
    const auto timeDefinitionBegin = xml.find("<unitDefinition id=\"time\">");
    REQUIRE(timeDefinitionBegin != std::string::npos);
    const auto timeDefinitionEnd = xml.find("</unitDefinition>", timeDefinitionBegin);
    REQUIRE(timeDefinitionEnd != std::string::npos);
    const auto timeDefinition = xml.substr(
        timeDefinitionBegin, timeDefinitionEnd - timeDefinitionBegin);
    CHECK(timeDefinition.find(
              "<unit kind=\"second\" exponent=\"1\" multiplier=\"60\" scale=\"0\"/>") !=
          std::string::npos);
    CHECK(timeDefinition.find("kind=\"dimensionless\"") == std::string::npos);
    CHECK(xml.find("<unitDefinition id=\"substance\">") != std::string::npos);
    CHECK(species.find(" substanceUnits=\"item\"") != std::string::npos);
    CHECK(species.find(" units=\"") == std::string::npos);
}

TEST_CASE("SBML L2V3 reader recovers reserved model defaults and species units") {
    const auto model = l2UnitModel();
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_sbml_units_l2_roundtrip.xml";
    {
        std::ofstream output(path);
        output << bng::io::SbmlWriter::write(*model, nullptr, options);
    }
    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    CHECK(parsed.unitDefaults.at("timeUnits") == "time");
    CHECK(parsed.unitDefinitions.at("time").find("60*second") !=
          std::string::npos);
    CHECK(parsed.unitDefaults.at("substanceUnits") == "substance");
    CHECK(parsed.unitDefaults.at("volumeUnits") == "volume");
    REQUIRE(parsed.speciesUnits.size() == 1);
    CHECK(parsed.speciesUnits.front() == "item");
}

TEST_CASE("SBML L2V3 rejects a distinct extent default") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    substanceUnits = item
    extentUnits = mole
  end units
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    CHECK_THROWS_WITH(
        bng::io::SbmlWriter::write(*model, nullptr, options),
        Catch::Matchers::ContainsSubstring("extentUnits='mole'") &&
            Catch::Matchers::ContainsSubstring("substanceUnits must be physically equivalent"));
}

TEST_CASE("SBML L2V3 rejects extent units with a near but non-unit conversion factor") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    substanceUnits = item
    extentUnits = almost_item
    unit almost_item = 1.0000000000005 * item
  end units
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    CHECK_THROWS_WITH(
        bng::io::SbmlWriter::write(*model, nullptr, options),
        Catch::Matchers::ContainsSubstring("extentUnits='almost_item'"));
}

TEST_CASE("SBML L2V3 rejects conflicting authored reserved unit IDs") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    timeUnits = second
    unit time = 60 * second
  end units
  begin parameters
    elapsed = 1 [time]
  end parameters
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    CHECK_THROWS_WITH(
        bng::io::SbmlWriter::write(*model, nullptr, options),
        Catch::Matchers::ContainsSubstring("reserved UnitDefinition id 'time'"));
}

TEST_CASE("SBML L2V3 validates model default dimensions") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  begin units
    timeUnits = litre
  end units
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::io::SbmlWriter::Options options;
    options.level = 2;
    options.version = 3;
    CHECK_THROWS_WITH(
        bng::io::SbmlWriter::write(*model, nullptr, options),
        Catch::Matchers::ContainsSubstring("timeUnits='litre' must have time dimension"));
}

TEST_CASE("compiled unit references drive SBML unit emission") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = litre
  unit per_s = second^-1
end units
begin parameters
  k = 1 [second^-2]
end parameters
)BNGL");
    REQUIRE(model != nullptr);

    const bng::compile::CompiledModel compiled(*model);
    const auto& unitReferences = compiled.metadata().resolvedUnitReferences;
    REQUIRE(unitReferences.count("per_s") == 1);
    REQUIRE(unitReferences.count("second^-2") == 1);
    CHECK(unitReferences.at("per_s").namedDefinition);
    CHECK_FALSE(unitReferences.at("second^-2").namedDefinition);
    CHECK(unitReferences.at("second^-2").unit.baseExponents.at(
              bng::units::BaseUnit::Second) == -2);
    CHECK(bng::io::sbml_units::enabled(compiled));
    CHECK(bng::io::sbml_units::modelAttributes(compiled).find(
              "timeUnits=\"second\"") != std::string::npos);
    CHECK(bng::io::sbml_units::attribute(compiled, "per_s") ==
          " units=\"per_s\"");
    CHECK(bng::io::sbml_units::attribute(compiled, "second^-2") ==
          " units=\"bng_unit_second__2\"");

    const auto definitions = bng::io::sbml_units::writeUnitDefinitions(compiled);
    CHECK(definitions.find("id=\"per_s\"") != std::string::npos);
    CHECK(definitions.find("id=\"bng_unit_second__2\"") != std::string::npos);
    CHECK(definitions.find(
              "kind=\"second\" exponent=\"-2\" multiplier=\"1\" scale=\"0\"") !=
          std::string::npos);
}

TEST_CASE("SBML unit factors are exact for inverse and higher-order units") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin units
  unit inverse_second_squared = 2 * second^-2
end units
begin parameters
  x = 1 [inverse_second_squared]
end parameters
)BNGL");
    REQUIRE(model != nullptr);

    const auto xml = bng::io::SbmlWriter::write(*model, nullptr);
    CHECK(xml.find("id=\"inverse_second_squared\"") != std::string::npos);
    CHECK(xml.find("kind=\"dimensionless\" exponent=\"1\" multiplier=\"2\" scale=\"0\"") != std::string::npos);
    CHECK(xml.find("kind=\"second\" exponent=\"-2\" multiplier=\"1\" scale=\"0\"") != std::string::npos);
}

TEST_CASE("SBML serializes Sat rates as MathML rather than an unresolved symbol",
          "[SbmlWriter][issue-277]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin parameters
  kcat 1.52
  Km 114.4
  n 2
end parameters
begin molecule types
  A()
  E()
end molecule types
begin seed species
  A() 10
  E() 10
end seed species
begin reaction rules
  A() + E() -> E() Sat(kcat, Km)
  A() + E() -> E() MM(kcat, Km)
  A() + E() -> E() Hill(kcat, Km, n)
end reaction rules
)BNGL");
    REQUIRE(model != nullptr);

    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    std::size_t rateStart = 0;
    std::size_t macroCount = 0;
    while ((rateStart = xml.find("<kineticLaw>", rateStart)) != std::string::npos) {
        const auto rateEnd = xml.find("</kineticLaw>", rateStart);
        REQUIRE(rateEnd != std::string::npos);
        const auto kineticLaw = xml.substr(rateStart, rateEnd - rateStart);
        CHECK(kineticLaw.find("<ci> sat </ci>") == std::string::npos);
        CHECK(kineticLaw.find("<ci> mm </ci>") == std::string::npos);
        CHECK(kineticLaw.find("<ci> hill </ci>") == std::string::npos);
        CHECK(kineticLaw.find("<ci> kcat </ci>") != std::string::npos);
        CHECK(kineticLaw.find("<ci> Km </ci>") != std::string::npos);
        CHECK(kineticLaw.find("<ci> S1 </ci>") != std::string::npos);
        // BNG2 RateLaw.pm and BNG3 OdeIntegrator retain additional reactants
        // as multiplicative factors for Sat and Hill; keep SBML aligned.
        CHECK(kineticLaw.find("<ci> S2 </ci>") != std::string::npos);
        ++macroCount;
        rateStart = rateEnd + std::string("</kineticLaw>").size();
    }
    CHECK(macroCount == 3);
}

TEST_CASE("unit-free SBML retains the legacy substance definition") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin parameters
  k 1
end parameters
)BNGL");
    REQUIRE(model != nullptr);

    const auto xml = bng::io::SbmlWriter::write(*model, nullptr);
    CHECK(xml.find("id=\"substance\"") != std::string::npos);
    CHECK(xml.find("units=\"nM\"") == std::string::npos);
}

TEST_CASE("BNGL writer round-trips unit declarations and annotations") {
    const auto model = unitModel();
    REQUIRE(model != nullptr);

    const auto bngl = bng::io::BnglWriter::write(*model);
    CHECK(bngl.find("begin units") != std::string::npos);
    CHECK(bngl.find("unit per_s = second^-1") != std::string::npos);
    CHECK(bngl.find("[nM]") != std::string::npos);
    CHECK(bngl.find("[fL]") != std::string::npos);

    const auto reparsed = bng::parser::parseModel(bngl);
    REQUIRE(reparsed != nullptr);
    CHECK(reparsed->getParameters().get("KD").getUnitName() == "nM");
    CHECK(reparsed->getCompartments().front().getUnitName() == "fL");
    CHECK(reparsed->getSeedSpecies().front().getUnitName() == "molecule");
}

TEST_CASE("unit-aware network lowering converts concentration seeds and rates once") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    substanceUnits = item
    volumeUnits = fL
  end units
  begin molecule types
    A()
  end molecule types
  begin compartments
    cell 3 1 [fL]
  end compartments
  begin parameters
    kon = 1 [M^-1*s^-1]
  end parameters
  begin seed species
    A()@cell 1 [M]
  end seed species
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative(0);
    REQUIRE(network.species.size() == 1);
    CHECK(network.species.get(0).getAmount() == Catch::Approx(6.02214076e8));

    const bng::ast::Rxn reaction("R", {0, 0}, {0}, "kon");
    const auto factor = bng::io::NetWriter::computeUnitConversionFactor(
        reaction, *model, network);
    REQUIRE(factor.has_value());
    CHECK(*factor == Catch::Approx(1.0e15 / 6.02214076e23));
}

TEST_CASE("SBML Core preserves unit-aware first-order decay on the generated count basis") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = fL
    extentUnits = item
    unit per_s = second^-1
  end units
  begin parameters
    k = 0.1 [per_s]
  end parameters
  begin molecule types
    A()
  end molecule types
  begin compartments
    cell 3 1 [fL]
  end compartments
  begin seed species
    A()@cell 1 [M]
  end seed species
  begin reaction rules
    A() -> 0 k
  end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);

    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    REQUIRE(network.species.size() == 1);
    CHECK(network.species.get(0).getAmount() == Catch::Approx(6.02214076e8));

    bng::engine::OdeOptions options;
    options.method = "cvode";
    options.tEnd = 10.0;
    options.nSteps = 10;
    const auto trajectory = bng::engine::OdeIntegrator(*model, network).integrate(options);
    REQUIRE_FALSE(trajectory.concentrations.empty());
    const double remaining = trajectory.concentrations.back().front() /
        network.species.get(0).getAmount();
    CHECK(remaining == Catch::Approx(std::exp(-0.1 * options.tEnd)).epsilon(2e-6));

    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    const auto modelTag = startTag(xml, "<model ");
    const auto species = startTag(xml, "<species id=\"S1\"");
    REQUIRE_FALSE(modelTag.empty());
    REQUIRE_FALSE(species.empty());
    CHECK(attributeValue(modelTag, "timeUnits") == "second");
    CHECK(attributeValue(modelTag, "substanceUnits") == "item");
    CHECK(attributeValue(modelTag, "extentUnits") == "item");
    CHECK(attributeValue(species, "substanceUnits") == "item");
    CHECK(std::stod(attributeValue(species, "initialAmount")) ==
          Catch::Approx(network.species.get(0).getAmount()).margin(1e-6));
    CHECK(xml.find("<parameter id=\"k\"") != std::string::npos);
    CHECK(xml.find("units=\"per_s\"") != std::string::npos);
    const auto lawStart = xml.find("<kineticLaw>");
    REQUIRE(lawStart != std::string::npos);
    const auto lawEnd = xml.find("</kineticLaw>", lawStart);
    REQUIRE(lawEnd != std::string::npos);
    const auto kineticLaw = xml.substr(lawStart, lawEnd - lawStart);
    CHECK(kineticLaw.find("<ci> k </ci>") != std::string::npos);
    CHECK(kineticLaw.find("<ci> S1 </ci>") != std::string::npos);
}

TEST_CASE("SBML Core writer and reader preserve unit metadata together") {
    const auto model = unitModel();
    REQUIRE(model != nullptr);
    const auto path = std::filesystem::temp_directory_path() / "bng3_sbml_units_roundtrip.xml";
    {
        std::ofstream output(path);
        output << bng::io::SbmlWriter::write(*model, nullptr);
    }
    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    CHECK(parsed.unitDefaults.at("substanceUnits") == "item");
    CHECK(parsed.unitDefaults.at("volumeUnits") == "litre");
    CHECK(parsed.unitDefinitions.at("nM").find("mole") != std::string::npos);
    CHECK(parsed.parameterUnits.at("KD") == "nM");
    CHECK(parsed.compartmentUnits.at("cyto") == "fL");
    REQUIRE(parsed.speciesUnits.size() == 1);
    CHECK(parsed.speciesUnits.front() == "item");
    REQUIRE(parsed.speciesInitialConcentrations.size() == 1);
    CHECK_FALSE(parsed.speciesInitialConcentrations.front());
}

TEST_CASE("SBML-Multi writes a state-bearing binding site as a binding site with features",
          "[sbml][multi]") {
    // Issue #161: x has states and binds, which the writer refused.  SBML
    // Multi lets a binding-site species type carry species feature types;
    // BNG2 (ComponentType.pm toSBMLMultiSpeciesTypeBinding) writes such a
    // component as a bindingSiteSpeciesType with its own feature type, the
    // state as a species feature on the binding-site instance, and the bond
    // status as an outward binding site.
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(x~u~p,y)
  B(a)
end molecule types
begin seed species
  A(x~u,y) 10
  B(a) 10
end seed species
begin reaction rules
  bind: A(x~p) + B(a) -> A(x~p!1).B(a!1) k
  phos: A(x~u) -> A(x~p) k
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    CHECK(xml.find("<multi:bindingSiteSpeciesType multi:id=\"bst_A_x_1\" multi:name=\"x\">") !=
          std::string::npos);
    CHECK(xml.find("multi:speciesFeatureType multi:id=\"bst_A_x_1_state\"") != std::string::npos);
    CHECK(xml.find("multi:possibleSpeciesFeatureValue multi:id=\"bst_A_x_1_state_p\"") !=
          std::string::npos);
    // The molecule type carries x as an instance of its binding site, not as
    // a molecule-level feature type.
    CHECK(xml.find("multi:speciesTypeInstance multi:id=\"st_A_component_1\" multi:name=\"x\" "
                   "multi:speciesType=\"bst_A_x_1\"") != std::string::npos);
    CHECK(xml.find("multi:speciesFeatureType multi:id=\"st_A_x_1\"") == std::string::npos);
    // The seed's state is a feature of that instance; its bond status is
    // an outward binding site.
    CHECK(xml.find("multi:speciesFeatureType=\"bst_A_x_1_state\" multi:occur=\"1\" "
                   "multi:component=\"st_A_component_1\"") != std::string::npos);
    CHECK(xml.find("multi:speciesFeatureValue multi:value=\"bst_A_x_1_state_u\"") !=
          std::string::npos);
    CHECK(xml.find("multi:outwardBindingSite multi:component=\"st_A_component_1\"") !=
          std::string::npos);
}

TEST_CASE("SBML-Multi absolute-flux rules use their own provenance without a name",
          "[sbml][multi][totalrate]") {
    auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 2
end parameters
begin molecule types
  A(x)
  B(y)
end molecule types
begin seed species
  A(x) 4
  B(y) 0
end seed species
begin reaction rules
  flux: A(x) -> B(y) k TotalRate
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    REQUIRE(model->getReactionRules().size() == 1);
    model->getReactionRules()[0].setAbsoluteFlux(true);
    model->getReactionRules()[0].setRuleName("");
    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    const auto law = xml.substr(xml.find("<kineticLaw>"),
                                xml.find("</kineticLaw>") - xml.find("<kineticLaw>"));
    CHECK(law.find("<ci> k </ci>") != std::string::npos);
    CHECK(law.find("<ci>S1</ci>") == std::string::npos);
}

TEST_CASE("SBML-Multi refuses source TotalRate match normalization without absolute flux",
          "[sbml][multi][totalrate]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 2
end parameters
begin molecule types
  A(x)
  B(y)
end molecule types
begin seed species
  A(x) 4
  B(y) 0
end seed species
begin reaction rules
  flux: A(x) -> B(y) k TotalRate
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    CHECK_FALSE(model->getReactionRules()[0].isAbsoluteFlux());
    CHECK_THROWS_AS(bng::io::SbmlMultiWriter::write(*model), std::invalid_argument);
}

TEST_CASE("SBML-Multi reuses a species object for repeated reaction patterns",
          "[sbml][multi]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(x~u~p,y)
  B(y)
  C(z)
end molecule types
begin seed species
  A(x~u,y) 10
  A(y,x~u) 5
end seed species
begin reaction rules
  first: A(x~u,y) -> B(y) k
  second: A(y,x~u) -> C(z) k
  third: A(x~p,y) -> B(y) k
  fourth: A(x!+,y) -> C(z) k
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);

    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    CHECK(xml.find("<species id=\"S1\"") != std::string::npos);
    CHECK(xml.find("<species id=\"S2\"") == std::string::npos);
    CHECK(xml.find("initialAmount=\"15\"") != std::string::npos);
    CHECK(xml.find("<species id=\"RR1_R1\"") == std::string::npos);
    CHECK(xml.find("<species id=\"RR2_R1\"") == std::string::npos);
    CHECK(xml.find("species=\"S1\"") != std::string::npos);
    CHECK(xml.find("species=\"RR1_R1\"") == std::string::npos);
    CHECK(xml.find("species=\"RR2_R1\"") == std::string::npos);
    CHECK(xml.find("<species id=\"RR3_R1\"") != std::string::npos);
    CHECK(xml.find("<species id=\"RR4_R1\"") != std::string::npos);
    CHECK(xml.find("species=\"RR3_R1\"") != std::string::npos);
    CHECK(xml.find("species=\"RR4_R1\"") != std::string::npos);
}

TEST_CASE("SBML-Multi writes observables as Core assignment rules over pattern species",
          "[sbml][multi]") {
    // Issue #161 item B: BNG2's Multi export carries one Core assignment rule
    // per observable (BNGOutput.pm writeSBMLMulti), summing the species that
    // stand for its patterns; a pattern written like a seed or rule pattern
    // reuses that species.  BNG3 wrote none.
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(x~u~p,y)
  B(a)
end molecule types
begin seed species
  A(x~u,y) 10
  B(a) 10
end seed species
begin observables
  Molecules AB A(x!1).B(a!1)
  Molecules Bfree B(a)
end observables
begin reaction rules
  bind: A(x~p) + B(a) -> A(x~p!1).B(a!1) k
  phos: A(x~u) -> A(x~p) k
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    CHECK(xml.find("<parameter id=\"AB\" name=\"AB\" value=\"0\" constant=\"false\"/>") !=
          std::string::npos);
    CHECK(xml.find("<assignmentRule variable=\"AB\">") != std::string::npos);
    CHECK(xml.find("<ci> O1_P1 </ci>") != std::string::npos);
    CHECK(xml.find("<species id=\"O1_P1\"") != std::string::npos);
    CHECK(xml.find("<assignmentRule variable=\"Bfree\">") != std::string::npos);
    CHECK(xml.find("<ci> S2 </ci>") != std::string::npos);
}

TEST_CASE("SBML Core observable ID does not collide with a compartment ID",
          "[sbml][observables]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin compartments
  comp2 3 1
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @comp2:A(b) 2
end seed species
begin observables
  Molecules comp2 @comp2:A(b)
end observables
begin reaction rules
  decay: @comp2:A(b) -> 0 0.5
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    CHECK(xml.find("<compartment id=\"comp2\"") != std::string::npos);
    // The observable's assignment-rule variable must be distinct from the
    // compartment ID (SBML 10301: one model-wide identifier namespace).
    CHECK(xml.find("<assignmentRule variable=\"comp2\">") == std::string::npos);
    CHECK(xml.find("<assignmentRule variable=\"obs_comp2\">") != std::string::npos);
}

TEST_CASE("SBML Core replaces a synthetic rate-rule reaction with its rule",
          "[sbml][rules]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
setOption("BNG3AbsoluteFluxRules", "__rate_rule_X")
begin molecule types
  X()
end molecule types
begin seed species
  X() 2
end seed species
begin observables
  Species X_amt X()
end observables
begin functions
  __rate_rule__X() = -X_amt
end functions
begin reaction rules
  __rate_rule_X: 0 -> X() __rate_rule__X() TotalRate
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    REQUIRE(network.reactions.size() == 1);
    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    CHECK(xml.find("<rateRule variable=\"S1\">") != std::string::npos);
    CHECK(xml.find("<listOfReactions>") == std::string::npos);
    CHECK(xml.find("<reaction ") == std::string::npos);
}

TEST_CASE("SBML Core does not mistake a rule-name prefix for rate-rule lowering",
          "[sbml][rules]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  k 1
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 2
end seed species
begin reaction rules
  __rate_rule_ordinary: X() -> 0 k
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    CHECK(xml.find("<rateRule ") == std::string::npos);
    CHECK(xml.find("<reaction id=\"R1\"") != std::string::npos);
    CHECK(xml.find("<ci> k </ci>") != std::string::npos);
}

TEST_CASE("SBML Core preserves event-assigned parameter IDs and mutability",
          "[sbml][events]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin parameters
  S1 0.75
  r 0.25
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Species A_total A()
end observables
begin reaction rules
  decay: A() -> 0 S1
end reaction rules
begin bng3_events version 1
  event "switch"
    trigger: A_total < 0.75
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: S1 = 1
  end event
end bng3_events
end model
)BNGL");
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator generator(*model);
    const auto network = generator.generateNative();
    const auto xml = bng::io::SbmlWriter::write(*model, &network);
    CHECK(xml.find("<parameter id=\"param_S1\" name=\"S1\" value=\"0.75\" constant=\"false\"") !=
          std::string::npos);
    CHECK(xml.find("<parameter id=\"r\" name=\"r\" value=\"0.25\" constant=\"true\"") !=
          std::string::npos);
    CHECK(xml.find("<eventAssignment variable=\"param_S1\">") != std::string::npos);
    CHECK(xml.find("<ci> param_S1 </ci>") != std::string::npos);

    // The native runtime re-evaluates dependent BNGL parameters after the
    // event. Export must not freeze one at its initial numeric value.
    model->getParameters().add(bng::ast::Parameter(
        "dependent", bng::ast::Expression::identifier("S1")));
    model->getParameters().evaluate("dependent");
    CHECK_THROWS_WITH(
        bng::io::SbmlWriter::write(*model, &network),
        Catch::Matchers::ContainsSubstring("event-dependent parameter 'dependent'"));
}

TEST_CASE("SBML-Multi preserves 17-digit compartment volume precision and expands multiple repeated site groups",
          "[sbml][multi]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin compartments
  c 3 1/3
end compartments
begin molecule types
  A(p~0~1, p~0~1, q~0~1, q~0~1)
end molecule types
begin seed species
  @c:A(p~0,p~1,q~0,q~1) 10
  @c:A(p~1,p~1,q~1,q~1) 5
end seed species
begin observables
  Molecules ObsPQ @c:A(p~1,q~1)
end observables
begin reaction rules
  @c:A(p~0) -> @c:A(p~1) 1
end reaction rules
end model
)BNGL");
    REQUIRE(model != nullptr);
    const auto xml = bng::io::SbmlMultiWriter::write(*model);
    CHECK(xml.find("size=\"0.33333333333333331\"") != std::string::npos);
    CHECK(xml.find("<species id=\"O1_P1\"") != std::string::npos);
    CHECK(xml.find("<species id=\"O1_P1_occ1_1_occ2_2\"") != std::string::npos);
    CHECK(xml.find("<species id=\"O1_P1_occ1_2_occ2_1\"") != std::string::npos);
    const auto ruleStart = xml.find("<assignmentRule variable=\"ObsPQ\">");
    REQUIRE(ruleStart != std::string::npos);
    const auto ruleEnd = xml.find("</assignmentRule>", ruleStart);
    const auto rule = xml.substr(ruleStart, ruleEnd - ruleStart);
    CHECK(rule.find("<ci> O1_P1 </ci>") != std::string::npos);
    CHECK(rule.find("<ci> O1_P1_occ1_1_occ2_2 </ci>") != std::string::npos);
    CHECK(rule.find("<ci> O1_P1_occ1_2_occ2_1 </ci>") != std::string::npos);
    CHECK(rule.find("<ci> S2 </ci>") != std::string::npos);
}

TEST_CASE("SBML-Multi refuses unrepresentable partial multi-state repeated components and >8-molecule observables",
          "[sbml][multi]") {
    const auto multiStateModel = bng::parser::parseModel(R"BNGL(
begin model
begin molecule types
  A(p~0~1, p~0~1, p~0~1)
end molecule types
begin seed species
  A(p~0,p~0,p~1) 5
end seed species
begin observables
  Molecules Obs01 A(p~0,p~1)
end observables
end model
)BNGL");
    REQUIRE(multiStateModel != nullptr);
    CHECK_THROWS_AS(bng::io::SbmlMultiWriter::write(*multiStateModel), std::invalid_argument);

    const auto largePatModel = bng::parser::parseModel(R"BNGL(
begin model
begin molecule types
  A(x)
end molecule types
begin seed species
  A(x) 10
end seed species
begin observables
  Molecules NineA A(x).A(x).A(x).A(x).A(x).A(x).A(x).A(x).A(x)
end observables
end model
)BNGL");
    REQUIRE(largePatModel != nullptr);
    CHECK_THROWS_AS(bng::io::SbmlMultiWriter::write(*largePatModel), std::invalid_argument);
}

TEST_CASE("Document simulation option bounds reject overflow, negative seed, and malformed sample_times",
          "[compile][math-audit-round13]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
simulate({method=>"ssa", t_end=>1, n_steps=>10, output_step_interval=>1e30, max_sim_steps=>1e30, seed=>-1, sample_times=>"[0, 0.5abc, 1]"})
simulate({method=>"ssa", t_end=>1, n_steps=>10, output_step_interval=>1.5, seed=>123.5, sample_times=>"[0, nan, 1]"})
simulate({method=>"ssa", t_end=>1, n_steps=>10, output_step_interval=>5, max_sim_steps=>100, seed=>42, sample_times=>[0, 0.5, 1]})
)BNGL");
    REQUIRE(model != nullptr);
    bng::compile::Document doc(*model);
    const auto actions = doc.protocol().actions;
    REQUIRE(actions.size() == 3);

    REQUIRE(actions[0].simulationOptions.has_value());
    CHECK_FALSE(actions[0].simulationOptions->outputStepInterval.has_value());
    CHECK(actions[0].simulationOptions->outputStepIntervalDiagnostic.has_value());
    CHECK_FALSE(actions[0].simulationOptions->maxSimSteps.has_value());
    CHECK(actions[0].simulationOptions->maxSimStepsDiagnostic.has_value());
    CHECK_FALSE(actions[0].simulationOptions->seed.has_value());
    CHECK(actions[0].simulationOptions->sampleTimesDiagnostic.has_value());

    REQUIRE(actions[1].simulationOptions.has_value());
    CHECK_FALSE(actions[1].simulationOptions->outputStepInterval.has_value());
    CHECK(actions[1].simulationOptions->outputStepIntervalDiagnostic.has_value());
    CHECK_FALSE(actions[1].simulationOptions->seed.has_value());
    CHECK(actions[1].simulationOptions->sampleTimesDiagnostic.has_value());

    REQUIRE(actions[2].simulationOptions.has_value());
    CHECK(actions[2].simulationOptions->outputStepInterval == 5);
    CHECK_FALSE(actions[2].simulationOptions->outputStepIntervalDiagnostic.has_value());
    CHECK(actions[2].simulationOptions->maxSimSteps == 100);
    CHECK_FALSE(actions[2].simulationOptions->maxSimStepsDiagnostic.has_value());
    CHECK(actions[2].simulationOptions->seed == 42U);
    CHECK_FALSE(actions[2].simulationOptions->sampleTimesDiagnostic.has_value());
    REQUIRE(actions[2].simulationOptions->sampleTimes.size() == 3);
    CHECK(actions[2].simulationOptions->sampleTimes[1] == Catch::Approx(0.5));
}

TEST_CASE("drivenArrheniusRate rejects negative and non-finite RT",
          "[energy][math-audit-round13]") {
    using bng::compile::energy::drivenArrheniusRate;
    const double qnan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    CHECK(std::isnan(drivenArrheniusRate(1.0, 0.0, 2.0, 0.0, 0.5, -1.0, true)));
    CHECK(std::isnan(drivenArrheniusRate(1.0, 0.0, 2.0, 0.0, 0.5, qnan, true)));
    CHECK(std::isnan(drivenArrheniusRate(1.0, 0.0, 2.0, 0.0, 0.5, inf, true)));
    CHECK(std::isnan(drivenArrheniusRate(1.0, 0.0, 2.0, 0.0, 0.5, -inf, false)));

    // RT == 0 preserves legacy unit-scale default; positive finite RT matches exact formula.
    CHECK(drivenArrheniusRate(1.0, 0.5, 2.0, 0.0, 0.5, 0.0, true) ==
          Catch::Approx(std::exp(-2.5)));
    CHECK(drivenArrheniusRate(1.0, 0.5, 2.0, 0.0, 0.5, 2.0, true) ==
          Catch::Approx(std::exp(-1.25)));
}

TEST_CASE("NFinput::parseSequence guards ULP stalling, drift, and missing colons",
          "[nfsim][math-audit-round13]") {
    std::vector<double> times;
    CHECK_FALSE(NFinput::parseSequence("garbage", times));
    CHECK(times.empty());

    // ULP-stalling range must fail cleanly rather than infinite-looping.
    CHECK_FALSE(NFinput::parseSequence("1e16:1:10000000000000010", times));
    CHECK(times.empty());

    // Exact dyadic step grid produces all endpoints cleanly.
    CHECK(NFinput::parseSequence("0:0.25:0.75", times));
    REQUIRE(times.size() == 4);
    CHECK(times[0] == Catch::Approx(0.0));
    CHECK(times[3] == Catch::Approx(0.75));

    // Single-point sequence appends cleanly when strictly greater than previous.
    CHECK(NFinput::parseSequence("5:1:5", times));
    REQUIRE(times.size() == 5);
    CHECK(times[4] == Catch::Approx(5.0));

    // Reversed range, non-positive step, and huge grids are rejected in O(1).
    CHECK_FALSE(NFinput::parseSequence("10:1:5", times));
    CHECK_FALSE(NFinput::parseSequence("6:0:10", times));
    CHECK_FALSE(NFinput::parseSequence("6:-1:10", times));
    CHECK_FALSE(NFinput::parseSequence("6:1e-100:10", times));
    CHECK_FALSE(NFinput::parseSequence("6:1:1e12", times));
    CHECK(times.size() == 5);

    // Overflow-spanning range with only 3 points must succeed cleanly via fma.
    std::vector<double> wideTimes;
    CHECK(NFinput::parseSequence("-1e308:1e308:1e308", wideTimes));
    REQUIRE(wideTimes.size() == 3);
    CHECK(wideTimes[0] == Catch::Approx(-1e308));
    CHECK(wideTimes[1] == Catch::Approx(0.0));
    CHECK(wideTimes[2] == Catch::Approx(1e308));
}

TEST_CASE("NFcore::Compartment constructor warns on non-finite size",
          "[nfsim][math-audit-round13]") {
    std::ostringstream captured;
    auto* prevBuf = std::cerr.rdbuf(captured.rdbuf());
    try {
        NFcore::Compartment okComp("C_ok", 3, 2.0);
        CHECK(okComp.getSize() == Catch::Approx(2.0));
        CHECK(captured.str().empty());

        NFcore::Compartment nanComp("C_nan", 3, std::numeric_limits<double>::quiet_NaN());
        CHECK(std::isnan(nanComp.getSize()));
        CHECK(captured.str().find("C_nan") != std::string::npos);

        captured.str("");
        captured.clear();
        NFcore::Compartment infComp("C_inf", 3, std::numeric_limits<double>::infinity());
        CHECK(std::isinf(infComp.getSize()));
        CHECK(captured.str().find("C_inf") != std::string::npos);
    } catch (...) {
        std::cerr.rdbuf(prevBuf);
        throw;
    }
    std::cerr.rdbuf(prevBuf);
}

TEST_CASE("NetworkRulePlan folds LogicalXor in local structural rate expressions",
          "[engine][math-audit-round13]") {
    const auto model = bng::parser::parseModel(R"BNGL(
begin model
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
  A(s~1) 10
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules A1 A(s~1)
end observables
begin functions
  xorRate(x) = (A0(x) > 0) ^^ (A1(x) > 0)
  xorSame(x) = (A0(x) > 0) ^^ (A0(x) > 0)
end functions
begin reaction rules
  %x:A() -> 0 xorRate(x)
  %x:A() -> A(s~1) xorSame(x)
end reaction rules
end model
generate_network({prune_zero_rates=>1})
)BNGL");
    REQUIRE(model != nullptr);
    bng::engine::NetworkGenerator gen(*model);
    const auto net = gen.generate(std::filesystem::path("xor_fold.bngl"));
    // xorRate(x) evaluates to 1.0 (kept for both A(s~0) and A(s~1));
    // xorSame(x) evaluates to 0.0 (pruned by rejectZeroRate via LogicalXor).
    CHECK(net.reactions.all().size() == 2);
    for (const auto& rxn : net.reactions.all()) {
        CHECK(rxn.getOriginRuleName().find("xorSame") == std::string::npos);
        CHECK(rxn.getProducts().empty());
    }
}

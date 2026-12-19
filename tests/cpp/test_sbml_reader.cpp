#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>

#include "actions/ActionDispatch.hpp"
#include "io/SbmlReader.hpp"
#include "parser/ParseBngl.hpp"
#include "tinyxml.h"

namespace {

void replaceAll(std::string& text, const std::string& from, const std::string& to) {
    std::size_t start = 0;
    while ((start = text.find(from, start)) != std::string::npos) {
        text.replace(start, from.size(), to);
        start += to.size();
    }
}

}  // namespace

TEST_CASE("SBML reader imports a flat reaction network", "[SbmlReader]") {
    const auto path = std::filesystem::temp_directory_path() / "bng3_sbml_reader_test.xml";
    std::ofstream out(path);
    out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version3" level="2" version="3">
  <model id="flat">
    <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="cell" initialAmount="2" name="A()"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="3"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="dim"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math></assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="S1"/></listOfReactants>
        <listOfProducts/>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k</ci><ci>S1</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>)xml";
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    REQUIRE(parsed.parameters.at("k") == 3.0);
    REQUIRE(parsed.functions.size() == 1);
    CHECK(parsed.functions.front().first == "dim");
    CHECK(parsed.functions.front().second == "k");
    REQUIRE(parsed.species.size() == 1);
    CHECK(parsed.species.front().first == "@cell::A()");
    CHECK(parsed.species.front().second == "2");
    REQUIRE(parsed.reactions.size() == 1);
    CHECK(parsed.reactions.front().find("1 1 0 k") != std::string::npos);
}

TEST_CASE("NET reader preserves expression rates and integer reaction references",
          "[NetReader][issue-105][issue-111]") {
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_net_reader_expression_rate.net";
    {
        std::ofstream out(path);
        out << R"net(# reaction expression round-trip contract
begin parameters
    1 kcat 3  # units=s-1
    2 Km 4
end parameters
begin species
    1 A() 2
    2 B() 0
end species
begin functions
    1 rate() kcat/(Km + S1)
end functions
begin reactions
    1 1 2 kcat/(Km + S1)
end reactions
)net";
    }

    const auto parsed = bng::io::NetReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    REQUIRE(parsed.species.size() == 2);
    CHECK(parsed.species[0].first == "A()");
    CHECK(parsed.parameterComments.at("kcat") == "# units=s-1");
    REQUIRE(parsed.functions.size() == 1);
    const std::pair<std::string, std::string> expectedFunction{
        "rate()", "kcat/(Km + S1)"};
    CHECK(parsed.functions[0] == expectedFunction);
    REQUIRE(parsed.reactions.size() == 1);
    CHECK(parsed.reactions.front() == "1 1 2 kcat/(Km + S1)");
}

TEST_CASE("NET reader accepts a declared observable with no species weights",
          "[NetReader][issue-274]") {
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_net_reader_empty_observable.net";
    {
        std::ofstream out(path);
        out << "begin groups\n"
            << "    1 Total 1\n"
            << "    2 Never \n"
            << "end groups\n";
    }

    const auto parsed = bng::io::NetReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    REQUIRE(parsed.observables.size() == 2);
    CHECK(parsed.observables[0].first == "Total");
    CHECK(parsed.observables[0].second == std::vector<std::string>{"1"});
    CHECK(parsed.observables[1].first == "Never");
    CHECK(parsed.observables[1].second.empty());
}

TEST_CASE("SBML reader rejects atomized conversion requests", "[SbmlReader]") {
    const auto path = std::filesystem::temp_directory_path() / "bng3_sbml_reader_atomize.xml";
    std::ofstream out(path);
    out << "<sbml><model id=\"empty\"/></sbml>\n";
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path, true);
    std::filesystem::remove(path);

    REQUIRE_FALSE(parsed.success);
    CHECK_FALSE(parsed.error.empty());
}

TEST_CASE("SBML reader recognizes structured BNG2 schema independent of IDs",
          "[SbmlReader]") {
    const auto source = std::filesystem::path(BNG3_SOURCE_DIR) / "tests" /
        "validation" / "Validate" / "INPUT_FILES" /
        "test_sbml_structured_SBML.xml";
    std::ifstream input(source);
    REQUIRE(input.good());
    std::string xml((std::istreambuf_iterator<char>(input)),
                    std::istreambuf_iterator<char>());
    replaceAll(xml, "id=\"plain2\"", "id=\"renamed_structured_model\"");
    replaceAll(xml, "MolA_MolB", "Alpha_Beta");
    replaceAll(xml, "MolA-P", "Alpha-P");
    replaceAll(xml, "(MolB)2", "(Beta)2");
    replaceAll(xml, "MolA", "Alpha");
    replaceAll(xml, "MolB", "Beta");
    replaceAll(xml, "S1", "species_a");
    replaceAll(xml, "S2", "species_b");
    replaceAll(xml, "S3", "complex_ab");
    replaceAll(xml, "S4", "modified_a");
    replaceAll(xml, "S5", "dimer_b");

    const auto path = std::filesystem::temp_directory_path() /
        "bng3_sbml_reader_structured_renamed.xml";
    std::ofstream out(path);
    out << xml;
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path, true);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    REQUIRE(parsed.species.size() == 5);
    REQUIRE(parsed.reactions.size() == 5);
    REQUIRE_FALSE(parsed.functions.empty());
    CHECK(parsed.functions.front().first.rfind("functionRate", 0) == 0);
    CHECK(parsed.functions.front().second == "k3_f*2");
    CHECK(parsed.species.front().first.find("Alpha(_p~0,beta)") != std::string::npos);
}

TEST_CASE("SBML reader rejects fractional stoichiometry instead of rounding",
          "[SbmlReader]") {
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_sbml_reader_fractional_stoich.xml";
    std::ofstream out(path);
    out << R"xml(<sbml><model id="flat"><listOfSpecies>
<species id="A" initialAmount="1" name="A"/>
</listOfSpecies><listOfReactions><reaction id="R">
<listOfReactants><speciesReference species="A" stoichiometry="1.5"/></listOfReactants>
<listOfProducts/><kineticLaw><math><ci>k</ci></math></kineticLaw>
</reaction></listOfReactions></model></sbml>)xml";
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE_FALSE(parsed.success);
    CHECK(parsed.error.find("positive integer") != std::string::npos);
}

TEST_CASE("SBML reader preserves grouping in compound kinetic laws",
          "[SbmlReader]") {
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_sbml_reader_compound_rate.xml";
    std::ofstream out(path);
    out << R"xml(<sbml xmlns="http://www.sbml.org/sbml/level2/version3" level="2" version="3">
  <model id="compound_rate">
    <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
    <listOfSpecies><species id="S1" compartment="cell" initialAmount="1" name="A()"/></listOfSpecies>
    <listOfReactions><reaction id="R1" reversible="false">
      <listOfReactants><speciesReference species="S1"/></listOfReactants>
      <listOfProducts/>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/>
        <apply><minus/><ci>k_forward</ci><ci>k_reverse</ci></apply><ci>S1</ci>
      </apply></math></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>)xml";
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    REQUIRE(parsed.reactions.size() == 1);
    CHECK(parsed.reactions.front().find("(k_forward-k_reverse)") != std::string::npos);
}

TEST_CASE("TinyXML parses numeric character references in source order") {
    TiXmlDocument document;
    document.Parse("<root>&#x41;&#xA9;&#160;</root>", nullptr, TIXML_ENCODING_UTF8);

    REQUIRE_FALSE(document.Error());
    const auto* root = document.FirstChildElement("root");
    REQUIRE(root != nullptr);
    REQUIRE(root->GetText() != nullptr);
    const std::string expected = std::string("A") + "\xC2\xA9\xC2\xA0";
    CHECK(root->GetText() == expected);
}

TEST_CASE("SBML reader preserves Core unit metadata") {
    const auto path = std::filesystem::temp_directory_path() / "bng3_sbml_reader_units.xml";
    std::ofstream out(path);
    out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version3" level="2" version="3">
  <model id="units" substanceUnits="item" volumeUnits="fL">
    <listOfUnitDefinitions>
      <unitDefinition id="per_s"><listOfUnits>
        <unit kind="second" exponent="-1"/>
      </listOfUnits></unitDefinition>
      <unitDefinition id="nM"><listOfUnits>
        <unit kind="mole" exponent="1" scale="-9"/>
        <unit kind="litre" exponent="-1"/>
      </listOfUnits></unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="cell" size="1" units="fL"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="cell" initialAmount="2" units="item" name="A()"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="3" units="per_s"/>
    </listOfParameters>
  </model>
</sbml>)xml";
    out.close();

    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    REQUIRE(parsed.success);
    CHECK(parsed.unitDefaults.at("substanceUnits") == "item");
    CHECK(parsed.unitDefaults.at("volumeUnits") == "fL");
    CHECK(parsed.unitDefinitions.at("per_s") == "second^-1");
    CHECK(parsed.unitDefinitions.at("nM").find("mole") != std::string::npos);
    CHECK(parsed.parameterUnits.at("k") == "per_s");
    CHECK(parsed.compartmentUnits.at("cell") == "fL");
    REQUIRE(parsed.speciesUnits.size() == 1);
    CHECK(parsed.speciesUnits.front() == "item");
}

TEST_CASE("SBML readFile preserves observable trajectories", "[SbmlReader][Actions]") {
    const auto directory = std::filesystem::temp_directory_path() /
        "bng3_sbml_readfile_observables";
    std::filesystem::create_directories(directory);
    const auto xml = std::filesystem::path(BNG3_SOURCE_DIR) / "tests" / "validation" /
        "Validate" / "INPUT_FILES" / "test_sbml_structured_SBML.xml";
    const auto source = directory / "runner.bngl";
    const std::string bngl = "readFile({file=>\"" + xml.generic_string() + "\",atomize=>1})\n"
        "generate_network({overwrite=>1})\n"
        "simulate({method=>\"ode\",t_end=>1,n_steps=>1})\n";
    auto model = bng::parser::parseModel(bngl);
    REQUIRE(model != nullptr);
    bng::actions::ActionDispatch::execute(*model, source);
    std::ifstream output(directory / "runner.gdat");
    REQUIRE(output.good());
    std::string header, initial, final;
    REQUIRE(static_cast<bool>(std::getline(output, header)));
    REQUIRE(static_cast<bool>(std::getline(output, initial)));
    REQUIRE(static_cast<bool>(std::getline(output, final)));
    CHECK(header.find("MolA_cell") != std::string::npos);
    double time = 0, value = 0;
    std::istringstream row(final);
    REQUIRE(static_cast<bool>(row >> time >> value));
    CHECK(time == Catch::Approx(1.0));
    CHECK(value == Catch::Approx(0.63723514).margin(1e-5));
    output.close();
    std::filesystem::remove_all(directory);
}

TEST_CASE("SBML reader substitutes stripped concentration reactant inside compound denominator",
          "[SbmlReader]") {
    const auto path = std::filesystem::temp_directory_path() /
        "bng3_sbml_poststrip_conc_test.xml";
    {
        std::ofstream out(path);
        out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="poststrip">
    <listOfCompartments><compartment id="cell" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="cell" initialConcentration="5" hasOnlySubstanceUnits="false"
               boundaryCondition="false" constant="false" name="A()"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="vmax" value="1" constant="true"/>
      <parameter id="km" value="2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts/>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/>
            <apply><divide/>
              <ci>vmax</ci>
              <apply><plus/><ci>km</ci><ci>S1</ci></apply>
            </apply>
            <ci>S1</ci>
          </apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>)xml";
    }
    const auto parsed = bng::io::SbmlReader::parse(path);
    std::filesystem::remove(path);

    INFO("SbmlReader error: " << parsed.error);
    REQUIRE(parsed.success);
    REQUIRE(parsed.reactions.size() == 1);
    const std::string& rate = parsed.reactions.front();
    CHECK(rate.find("S1") != std::string::npos);
    CHECK(rate.find("/2)") != std::string::npos);
}

TEST_CASE("SBML reader rejects invalid SIds and trailing parameter garbage",
          "[SbmlReader][security]") {
    const auto badSidPath = std::filesystem::temp_directory_path() /
        "bng3_sbml_bad_sid_test.xml";
    {
        std::ofstream out(badSidPath);
        out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="bad_sid">
    <listOfCompartments><compartment id="1bad" size="1" constant="true"/></listOfCompartments>
  </model>
</sbml>)xml";
    }
    const auto badSidRes = bng::io::SbmlReader::parse(badSidPath);
    std::filesystem::remove(badSidPath);
    CHECK_FALSE(badSidRes.success);
    CHECK(badSidRes.error.find("invalid SId") != std::string::npos);

    const auto badParamPath = std::filesystem::temp_directory_path() /
        "bng3_sbml_bad_param_test.xml";
    {
        std::ofstream out(badParamPath);
        out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="bad_param">
    <listOfParameters><parameter id="k" value="1.5abc" constant="true"/></listOfParameters>
  </model>
</sbml>)xml";
    }
    const auto badParamRes = bng::io::SbmlReader::parse(badParamPath);
    std::filesystem::remove(badParamPath);
    CHECK_FALSE(badParamRes.success);
    CHECK(badParamRes.error.find("invalid numeric value") != std::string::npos);
}

TEST_CASE("SBML reader lowers ceiling to ceil and handles extreme unit multiplier*10^scale",
          "[SbmlReader][MathAuditRound4]") {
    const auto ceilPath = std::filesystem::temp_directory_path() /
        "bng3_sbml_ceiling_test.xml";
    {
        std::ofstream out(ceilPath);
        out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ceil_model">
    <listOfUnitDefinitions>
      <unitDefinition id="scaled_time">
        <listOfUnits>
          <unit kind="second" exponent="1" scale="-400" multiplier="1e200"/>
        </listOfUnits>
      </unitDefinition>
      <unitDefinition id="subnormal_scale_time">
        <listOfUnits>
          <unit kind="second" exponent="1" scale="-315" multiplier="1e200"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="1.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <apply><ceiling/><ci>k</ci></apply>
              <ci>A</ci>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>)xml";
    }
    const auto parsed = bng::io::SbmlReader::parse(ceilPath);
    std::filesystem::remove(ceilPath);
    INFO("SbmlReader error: " << parsed.error);
    REQUIRE(parsed.success);
    REQUIRE(parsed.reactions.size() == 1);
    CHECK(parsed.reactions.front().find("ceil(") != std::string::npos);
    CHECK(parsed.reactions.front().find("ceiling(") == std::string::npos);
    REQUIRE(parsed.unitDefinitions.count("subnormal_scale_time") == 1);
    const auto& subnormalExpr = parsed.unitDefinitions.at("subnormal_scale_time");
    const auto starPos = subnormalExpr.find('*');
    REQUIRE(starPos != std::string::npos);
    const double parsedFactor = std::stod(subnormalExpr.substr(0, starPos));
    CHECK(parsedFactor == Catch::Approx(1e-115).epsilon(1e-12));

    // Trailing garbage in unit scale must be rejected instead of silently truncated.
    const auto badScalePath = std::filesystem::temp_directory_path() /
        "bng3_sbml_bad_unit_scale.xml";
    {
        std::ofstream out(badScalePath);
        out << R"xml(<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="bad_scale">
    <listOfUnitDefinitions>
      <unitDefinition id="bad_time">
        <listOfUnits>
          <unit kind="second" exponent="1" scale="2.5" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
  </model>
</sbml>)xml";
    }
    const auto badScaleRes = bng::io::SbmlReader::parse(badScalePath);
    std::filesystem::remove(badScalePath);
    CHECK_FALSE(badScaleRes.success);
    CHECK(badScaleRes.error.find("multiplier/scale is invalid") != std::string::npos);
}

TEST_CASE("SBML reader preserves hasEvents on parse(filepath) and ActionDispatch routes events through atomizer",
          "[SbmlReader][Actions][Events]") {
    const auto emptyRes = bng::io::SbmlReader::parseString("");
    CHECK_FALSE(emptyRes.success);
    CHECK_FALSE(emptyRes.error.empty());

    const auto directory = std::filesystem::temp_directory_path() /
        "bng3_sbml_readfile_events_routing";
    std::filesystem::create_directories(directory);
    const auto xmlPath = directory / "event_model.xml";
    {
        std::ofstream out(xmlPath);
        out << R"xml(<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="event_routing">
    <listOfCompartments>
      <compartment id="cell" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" name="A()"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference species="S1" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><divide/><cn>40</cn><apply><plus/><cn>1</cn><apply><times/><cn>0.1</cn><ci>S1</ci></apply></apply></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="jump" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><ci>S1</ci><cn>10</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S1">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>100</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>)xml";
    }

    const auto parsed = bng::io::SbmlReader::parse(xmlPath);
    INFO("SbmlReader error: " << parsed.error);
    REQUIRE(parsed.success);
    REQUIRE(parsed.events.size() == 1);
    CHECK(parsed.hasEvents);

    const auto source = directory / "runner.bngl";
    const std::string bngl = "readFile({file=>\"" + xmlPath.generic_string() + "\"})\n"
        "simulate({method=>\"ode\",t_end=>1,n_steps=>2})\n";
    auto model = bng::parser::parseModel(bngl);
    REQUIRE(model != nullptr);
    bng::actions::ActionDispatch::execute(*model, source);
    CHECK(model->getEvents().size() == 1);

    std::ifstream output(directory / "runner.gdat");
    REQUIRE(output.good());
    std::string header, row0, row1, row2;
    REQUIRE(static_cast<bool>(std::getline(output, header)));
    REQUIRE(static_cast<bool>(std::getline(output, row0)));
    REQUIRE(static_cast<bool>(std::getline(output, row1)));
    REQUIRE(static_cast<bool>(std::getline(output, row2)));
    double tFinal = 0.0, s1Final = 0.0;
    std::istringstream iss(row2);
    REQUIRE(static_cast<bool>(iss >> tFinal >> s1Final));
    CHECK(tFinal == Catch::Approx(1.0));
    CHECK(s1Final == Catch::Approx(-10.0 + std::sqrt(12600.0)).margin(1e-3));
    output.close();
    std::filesystem::remove_all(directory);
}

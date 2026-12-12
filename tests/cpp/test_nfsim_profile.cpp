#include <catch2/catch_test_macros.hpp>

#include "NFcore/NFcore.hh"
#include "NFcore/profile.hh"
#include "NFinput/NFinput.hh"
#include "NFreactions/reactantLists/reactantList.hh"

#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

TEST_CASE("NFsim profiler records bounded phase and reaction diagnostics") {
    NFcore::NFsimProfile profile;
    CHECK_FALSE(profile.isEnabled());

    profile.enable("-");
    CHECK(profile.isEnabled());
    profile.recordPhase("parse", 0);
    profile.beginReactionFire(7, "r\tname");
    profile.recordMatchCandidate();
    profile.recordMembershipUpdate();
    profile.recordBind(0.125);
    const NFcore::ProfileConnectivityContext previous =
        profile.beginConnectivityContext(NFcore::PROFILE_CONNECTIVITY_MATCHING);
    profile.recordConnectivity(0.25, 3, 4,
                               NFcore::PROFILE_CONNECTIVITY_MATCHING,
                               11, 15, 7);
    profile.endConnectivityContext(previous);
    profile.recordReactionFire(7, "r\tname", 0, false);

    std::ostringstream output;
    profile.write(output);
    const std::string report = output.str();
    CHECK(report.find("# NFsim opt-in profile v4") != std::string::npos);
    CHECK(report.find("phase\tparse\t") != std::string::npos);
    CHECK(report.find("reaction\t7\tr name\t1\t0\t") != std::string::npos);
    CHECK(report.find("connectivity_context\t7\tr name\tmatching\t1\t3\t4\t")
          != std::string::npos);
}

TEST_CASE("NFsim profiler reset removes prior samples") {
    NFcore::NFsimProfile profile;
    profile.enable("-");
    profile.beginReactionFire(9, "old");
    profile.recordReactionFire(9, "old", 0, true);
    profile.reset();

    std::ostringstream output;
    profile.write(output);
    CHECK(output.str().find("reaction\t9\t") == std::string::npos);
}

TEST_CASE("NFsim XML inline TFUN parser rejects nan and inf in xData and yData") {
    const auto makeXml = [](const std::string& xData, const std::string& yData) {
        return std::string(R"XML(<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="bad_tfun">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"/>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A()" Fixed="0">
        <ListOfMolecules>
          <Molecule id="S1_M1" name="A"/>
        </ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R1" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules>
              <Molecule id="RR1_RP1_M1" name="A"/>
            </ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns/>
        <RateLaw id="RR1_RateLaw" type="Function" name="f_rate" totalrate="0"/>
        <Map/>
        <ListOfOperations>
          <Delete id="RR1_RP1" DeleteMolecules="0"/>
        </ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="A_obs" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A"/>
            </ListOfMolecules>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions>
      <Function id="f_rate" type="TFUN" mode="inline" ctrName="time" method="linear" xData=")XML") +
               xData + "\" yData=\"" + yData + R"XML(">
        <ListOfReferences>
          <Reference name="time" type="Time"/>
        </ListOfReferences>
        <Expression>__TFUN_VAL__</Expression>
      </Function>
    </ListOfFunctions>
  </model>
</sbml>)XML";
    };

    const auto xmlPath = std::filesystem::temp_directory_path() / "bng3_r10_bad_tfun.xml";
    // Control: valid finite inline TFUN XML must load cleanly.
    {
        std::ofstream out(xmlPath);
        out << makeXml("0,1,2", "1,2,3");
    }
    int suggestedTraversalLimit = 0;
    NFcore::System* validSys = NFinput::initializeFromXML(
        xmlPath.string(), false, 1000, false, suggestedTraversalLimit);
    REQUIRE(validSys != nullptr);
    delete validSys;

    const std::pair<std::string, std::string> badCases[] = {
        {"0,nan,2", "1,2,3"},
        {"0,1,inf", "1,2,3"},
        {"0,1,2", "1,nan,3"},
        {"0,1,2", "1,-inf,3"},
    };
    for (const auto& [xs, ys] : badCases) {
        {
            std::ofstream out(xmlPath);
            out << makeXml(xs, ys);
        }
        NFcore::System* sys = nullptr;
        suggestedTraversalLimit = 0;
        bool rejected = false;
        try {
            sys = NFinput::initializeFromXML(
                xmlPath.string(), false, 1000, false, suggestedTraversalLimit);
            rejected = (sys == nullptr);
        } catch (const std::exception&) {
            rejected = true;
        }
        delete sys;
        std::error_code ec;
        std::filesystem::remove(xmlPath, ec);
        CHECK(rejected);
    }
}

TEST_CASE("ReactantList::pickRandomFromPopulation rejects zero population cleanly") {
    NFcore::ReactantList list(0, nullptr, 1, nullptr);
    NFcore::NfsimRNG rng(42UL);
    NFcore::MappingSet* picked = nullptr;
    CHECK_THROWS_AS(list.pickRandomFromPopulation(picked, rng), std::runtime_error);
}

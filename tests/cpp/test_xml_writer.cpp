// Focused XmlWriter regression tests for the BNG2-parity report slice.
//
// Each case reproduces a validated difference between BNG3 XML output and
// BNG2 (bionetgen 0.8.7) writeXML, with BNG2's RxnRule.pm / SpeciesGraph.pm
// as oracle. Expected strings were diffed against BNG2-generated XML.
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "ast/Model.hpp"
#include "compile/CompiledModel.hpp"
#include "compile/RuleUnitConversion.hpp"
#include "compile/energy/EnergyDeltaPlan.hpp"
#include "io/BnglWriter.hpp"
#include "io/ResolvedExpressionMathML.hpp"
#include "io/XmlWriter.hpp"
#include "nfsim/NFutil/nfsim_rng.h"
#include "parser/ParseBngl.hpp"

using namespace bng;

namespace {

std::string writeXml(const char* source) {
    auto model = parser::parseModel(source);
    REQUIRE(model != nullptr);
    return io::XmlWriter::write(*model);
}

} // namespace

TEST_CASE("XmlWriter preserves population molecule types and species syntax") {
    const auto model = parser::parseModel(R"BNGL(
begin model
begin molecule types
    A(a)
    P() population
end molecule types
begin seed species
    P() 10
end seed species
end model
)BNGL");
    REQUIRE(model != nullptr);

    const auto bngl = io::BnglWriter::write(*model);
    CHECK_THAT(bngl, Catch::Matchers::ContainsSubstring("P population"));
    const auto roundTrip = parser::parseModel(bngl);
    REQUIRE(roundTrip != nullptr);
    const auto populationType = std::find_if(
        roundTrip->getMoleculeTypes().begin(), roundTrip->getMoleculeTypes().end(),
        [](const auto& type) { return type.getName() == "P"; });
    REQUIRE(populationType != roundTrip->getMoleculeTypes().end());
    CHECK(populationType->isPopulation());

    const auto xml = io::XmlWriter::write(*roundTrip);
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<MoleculeType id=\"P\" population=\"1\"/>"));
    CHECK(xml.find("<MoleculeType id=\"P\">\n        <ListOfComponentTypes>") == std::string::npos);
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring("name=\"P()\""));
}

TEST_CASE("XmlWriter degrades a single molecule per molecule with DeleteMolecules") {
    // BNG2 RxnRule.pm findMap: with the DeleteMolecules modifier every deleted
    // molecule gets its own <Delete> with flag 1, even for pure degradation.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    Rule03: A()->0 k1 DeleteMolecules
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Delete id=\"RR1_RP1_M1\" DeleteMolecules=\"1\"/>"));
    CHECK(xml.find("<Delete id=\"RR1_RP1\" DeleteMolecules=\"0\"/>") ==
          std::string::npos);
}

TEST_CASE("XmlWriter deletes a partial pattern per molecule without the modifier") {
    // BNG2: deletedCount (1) < totalMolecules (2), so per-molecule <Delete>
    // with flag 0; the surviving molecule keeps its MapItem target.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k2 1.0
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) 10
    B(a) 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    Rule04: A(b!1).B(a!1)->A(b) k2
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Delete id=\"RR1_RP1_M2\" DeleteMolecules=\"0\"/>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<MapItem sourceID=\"RR1_RP1_M1\" targetID=\"RR1_PP1_M1\"/>"));
    CHECK(xml.find("<Delete id=\"RR1_RP1\" DeleteMolecules=\"0\"/>") ==
          std::string::npos);
}

TEST_CASE("XmlWriter keeps whole-pattern deletion for full patterns without the modifier") {
    // BNG2: every molecule of the pattern deleted and no DeleteMolecules
    // modifier, so the whole reactant pattern is deleted with flag 0.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k2 1.0
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) 10
    B(a) 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    A(b!1).B(a!1)->0 k2
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Delete id=\"RR1_RP1\" DeleteMolecules=\"0\"/>"));
}

TEST_CASE("XmlWriter writes observable quantifiers as Pattern attributes") {
    // BNG2 SpeciesGraph.pm toXML: the quantifier becomes relation/quantity on
    // <Pattern> (< and > escaped) and the molecule name stays bare.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin molecule types
    R(l)
end molecule types
begin seed species
    R(l) 10
end seed species
begin observables
    Molecules Rmon R==1
    Molecules Rbig R>20
    Molecules Rle R<=3
end observables
begin reaction rules
    R(l)->0 k1 DeleteMolecules
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Pattern id=\"O1_P1\" automorphisms=\"1\" relation=\"==\" quantity=\"1\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Pattern id=\"O2_P1\" automorphisms=\"1\" relation=\"&gt;\" quantity=\"20\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Pattern id=\"O3_P1\" automorphisms=\"1\" relation=\"&lt;=\" quantity=\"3\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"O1_P1_M1\" name=\"R\">"));
    CHECK(xml.find("name=\"R==") == std::string::npos);
    CHECK(xml.find("name=\"R&gt;") == std::string::npos);
}

TEST_CASE("XmlWriter includes observable pattern automorphism counts") {
    // BNG2 SpeciesGraph::readString counts self-embeddings for XML patterns.
    // Two equivalent sites on R give the symmetric pattern R(x,x) two
    // automorphisms, which consumers use for molecule-observable semantics.
    const std::string xml = writeXml(R"(
begin model
begin molecule types
    R(x,x)
end molecule types
begin observables
    Molecules Rfree R(x,x)
end observables
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Pattern id=\"O1_P1\" automorphisms=\"2\">"));
}

TEST_CASE("XmlWriter orders DeleteBond before AddBond in bond-swap rules") {
    // BNG2 RxnRule.pm toXML orders operations to match application order, so
    // the broken bond is deleted before the new bond is added. A strict reader
    // rejects an AddBond to a site the pattern still shows as bound.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin molecule types
    A(b,s~U~P)
    B(a)
    C(a)
end molecule types
begin seed species
    A(b,s~U) 10
    B(a) 10
    C(a) 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    swap: A(b!1,s~U).B(a!1)+C(a)->A(b!2,s~P).C(a!2)+B(a) k1
end reaction rules
end model
)");
    const std::string expected =
        "          <StateChange site=\"RR1_RP1_M1_C2\" finalState=\"P\"/>\n"
        "          <DeleteBond site1=\"RR1_RP1_M1_C1\" site2=\"RR1_RP1_M2_C1\"/>\n"
        "          <AddBond site1=\"RR1_RP1_M1_C1\" site2=\"RR1_RP2_M1_C1\"/>\n";
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(expected));
}

TEST_CASE("XmlWriter emits product AddBonds for zero-order synthesis") {
    // BNG2 emits EdgeAdd with product-side ids for 0->complex synthesis; the
    // early return in ReactionRule::initialize leaves no bond record, so the
    // writer derives the bonds from the product patterns.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) 10
    B(a) 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    synth: 0->A(b!1).B(a!1) k1
end reaction rules
end model
)");
    const std::string expected =
        "          <Add id=\"RR1_PP1_M1\"/>\n"
        "          <Add id=\"RR1_PP1_M2\"/>\n"
        "          <AddBond site1=\"RR1_PP1_M1_C1\" site2=\"RR1_PP1_M2_C1\"/>\n";
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(expected));
}

TEST_CASE("XmlWriter wraps TotalRate elementary rates in a Function") {
    // BNG2 RateLaw.pm newRateLaw forces even a plain constant rate into a
    // generated zero-argument function when TotalRate is present (force_fcn).
    const std::string xml = writeXml(R"(
begin model
begin parameters
    kf 1.0
    kr 2.0
end parameters
begin molecule types
    A(s)
    B(t)
end molecule types
begin seed species
    A(s) 10
    B(t) 10
end seed species
begin observables
    Molecules Atot A()
end observables
begin reaction rules
    tr: A(s)+B(t)<->A(s!1).B(t!1) kf, kr TotalRate
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<RateLaw id=\"RR1_RateLaw\" type=\"Function\" totalrate=\"1\""));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<RateLaw id=\"RR1r_RateLaw\" type=\"Function\" totalrate=\"1\""));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Function id=\"__bng3_reaction_rate_RR1\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Reference name=\"kf\" type=\"Constant\"/>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring("<Expression>kf</Expression>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring("<Expression>kr</Expression>"));
    CHECK(xml.find("type=\"Ele\"") == std::string::npos);
}

TEST_CASE("XmlWriter lists call-site tags for local function rates") {
    // BNG2 writes the call-site tag (x) in the RateLaw argument list, never
    // the declared formal (z). ft_local_functions used to fail with
    // "dynamic rate argument 'z' has no scoped reactant".
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k_base 1.0
    J 0.5
end parameters
begin molecule types
    S(nbr,sp~up~dn)
end molecule types
begin seed species
    S(nbr!1,sp~dn).S(nbr!1,sp~dn) 1
end seed species
begin observables
    Molecules NbrUp S(nbr!0).S(nbr!0,sp~up)
end observables
begin functions
    flipUp(z) = k_base * exp(-J * (1 - NbrUp(z)))
end functions
begin reaction rules
    S%x(sp~dn) -> S%x(sp~up) flipUp(x)
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Argument id=\"x\" type=\"ObjectReference\" value=\"RR1_RP1_M1\"/>"));
    CHECK(xml.find("dynamic rate argument") == std::string::npos);
    // The declared formal stays on the Function definition, not the RateLaw.
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring("<Function id=\"flipUp\""));
}

TEST_CASE("XmlWriter distinguishes leading species labels from molecule labels") {
    const std::string speciesScoped = writeXml(R"(
begin model
begin molecule types
    A(s~u~p)
    I(i)
end molecule types
begin seed species
    A(s~u!1).I(i!1) 1
end seed species
begin observables
    Molecules I_total I()
end observables
begin functions
    f(x) = I_total(x)
end functions
begin reaction rules
    %x:A(s~u!1).I(i!1) -> A(s~p!1).I(i!1) f(x)
end reaction rules
end model
)");
    CHECK_THAT(speciesScoped, Catch::Matchers::ContainsSubstring(
        "<ReactantPattern id=\"RR1_RP1\" label=\"x\">"));
    CHECK_THAT(speciesScoped, Catch::Matchers::ContainsSubstring(
        "<Argument id=\"x\" type=\"ObjectReference\" value=\"RR1_RP1\"/>"));
    CHECK(speciesScoped.find("<Molecule id=\"RR1_RP1_M1\" name=\"A\" label=\"x\"") ==
          std::string::npos);

    const std::string moleculeScoped = writeXml(R"(
begin model
begin molecule types
    A(s~u~p)
    I(i)
end molecule types
begin seed species
    A(s~u!1).I(i!1) 1
end seed species
begin observables
    Molecules I_total I()
end observables
begin functions
    f(x) = I_total(x)
end functions
begin reaction rules
    A%x(s~u!1).I(i!1) -> A%x(s~p!1).I(i!1) f(x)
end reaction rules
end model
)");
    CHECK_THAT(moleculeScoped, Catch::Matchers::ContainsSubstring(
        "<ReactantPattern id=\"RR1_RP1\">"));
    CHECK_THAT(moleculeScoped, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"RR1_RP1_M1\" name=\"A\" label=\"x\">"));
    CHECK_THAT(moleculeScoped, Catch::Matchers::ContainsSubstring(
        "<Argument id=\"x\" type=\"ObjectReference\" value=\"RR1_RP1_M1\"/>"));
    CHECK_THAT(moleculeScoped, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"RR1_PP1_M1\" name=\"A\" label=\"x\">"));
    CHECK_THAT(moleculeScoped, Catch::Matchers::ContainsSubstring(
        "<MapItem sourceID=\"RR1_RP1_M1\" targetID=\"RR1_PP1_M1\"/>"));
}

TEST_CASE("XmlWriter binds reverse species scopes to reverse reactants") {
    const std::string xml = writeXml(R"(
begin model
begin molecule types
    A()
    B()
end molecule types
begin observables
    Molecules A_total A()
    Molecules B_total B()
end observables
begin functions
    fromA(x) = A_total(x)
    fromB(x) = B_total(x)
end functions
begin reaction rules
    %x:A() <-> %x:B() fromA(x), fromB(x)
end reaction rules
end model
)");

    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Argument id=\"x\" type=\"ObjectReference\" value=\"RR1_RP1\"/>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Argument id=\"x\" type=\"ObjectReference\" value=\"RR1r_RP1\"/>"));
}

TEST_CASE("XmlWriter refuses ambiguous local scope anchors") {
    auto model = parser::parseModel(R"(
begin model
begin molecule types
    A()
    B()
    C()
end molecule types
begin functions
    f(x) = 1
end functions
begin reaction rules
    A%x() + B%x() -> C() f(x)
end reaction rules
end model
)");
    REQUIRE(model != nullptr);
    CHECK_THROWS(io::XmlWriter::write(*model));
}
TEST_CASE("reactant unit conversion helper mirrors NetWriter") {
    using bng::compile::ReactantCompartment;
    using bng::compile::reactantUnitConversionFactor;

    // Bimolecular in one volume V -> 1/V.
    CHECK(reactantUnitConversionFactor({{3, 3.0}, {3, 3.0}}) ==
          Catch::Approx(1.0 / 3.0));
    // Unimolecular -> no conversion (the single compartment is the anchor).
    CHECK_FALSE(reactantUnitConversionFactor({{3, 3.0}}).has_value());
    // No compartmented reactants -> no conversion.
    CHECK_FALSE(reactantUnitConversionFactor({}).has_value());
    // A surface is the anchor, so a paired volume stays in the denominator.
    CHECK(reactantUnitConversionFactor({{2, 2.0}, {3, 5.0}}) ==
          Catch::Approx(1.0 / 5.0));
    // Distinct volume sizes -> 1/product of the remaining size after the anchor.
    CHECK(reactantUnitConversionFactor({{3, 2.0}, {3, 5.0}}) ==
          Catch::Approx(1.0 / 5.0));
    // Two surfaces anchor one, keeping the other.
    CHECK(reactantUnitConversionFactor({{2, 2.0}, {2, 5.0}}) ==
          Catch::Approx(1.0 / 5.0));
    // 1-D/0-D compartments: BNG2 2.9.3 rejects these at parse time, so Perl has
    // no rule. This helper deliberately generalizes the anchor rule to any
    // dimension instead of silently dropping the conversion (which would
    // understate a length/point-based count rate).
    CHECK(reactantUnitConversionFactor({{1, 4.0}, {1, 4.0}}) ==
          Catch::Approx(1.0 / 4.0));
    CHECK(reactantUnitConversionFactor({{0, 4.0}, {0, 4.0}}) ==
          Catch::Approx(1.0 / 4.0));
    // Mixed: the 3-D volume is the anchor, so the 1-D length stays.
    CHECK(reactantUnitConversionFactor({{1, 4.0}, {3, 5.0}}) ==
          Catch::Approx(1.0 / 4.0));
    // A surface still wins the anchor over lower-dimensional reactants.
    CHECK(reactantUnitConversionFactor({{2, 2.0}, {1, 3.0}, {1, 3.0}}) ==
          Catch::Approx(1.0 / 9.0));
    // Three 1-D reactants: one anchors, two remain.
    CHECK(reactantUnitConversionFactor({{1, 2.0}, {1, 3.0}, {1, 4.0}}) ==
          Catch::Approx(1.0 / 12.0));
}

TEST_CASE("XmlWriter preserves reactant volume provenance for runtime conversion") {
    // NFsim applies the Rxn.pm 1/product(sizes) factor when it loads the rule,
    // using the current compartment sizes. The writer must therefore keep the
    // source rate expression and the compartment's size parameter instead of
    // baking a load-time numeric factor, so a later parameter update can
    // rescale the rate exactly once.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k 0.8
    Vc 3
end parameters
begin compartments
    cell 3 Vc
end compartments
begin molecule types
    A()
    D()
end molecule types
begin seed species
    @cell:A() 20
end seed species
begin reaction rules
    @cell:A() + @cell:A() -> @cell:D() k
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "sizeParameter=\"Vc\""));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<RateConstant value=\"k\"/>"));
    CHECK(xml.find("<RateConstant value=\"0.26666666666666666\"/>") ==
          std::string::npos);

    const std::string unitVolumeXml = writeXml(R"(
begin model
begin parameters
    k 0.8
end parameters
begin compartments
    cell 3 1
end compartments
begin molecule types
    A()
    D()
end molecule types
begin seed species
    @cell:A() 20
end seed species
begin reaction rules
    @cell:A() + @cell:A() -> @cell:D() k
end reaction rules
end model
)");
    CHECK_THAT(unitVolumeXml, Catch::Matchers::ContainsSubstring(
        "<RateConstant value=\"k\"/>"));
}

TEST_CASE("XmlWriter records non-constant compartment size provenance") {
    // A general arithmetic size keeps its expression so a reader can refresh
    // the size when a referenced parameter changes. A constant literal must not
    // claim expression provenance: it is already a static size.
    const std::string expressionXml = writeXml(R"(
begin model
begin parameters
    V1 2
    V2 3
end parameters
begin compartments
    cell 3 V1*V2
end compartments
begin molecule types
    A()
end molecule types
begin seed species
    @cell:A() 0
end seed species
begin reaction rules
    @cell:A() -> @cell:A() 0.1
end reaction rules
end model
)");
    CHECK_THAT(expressionXml, Catch::Matchers::ContainsSubstring(
        "sizeExpression=\"(V1 * V2)\""));
    CHECK(expressionXml.find("sizeParameter=") == std::string::npos);

    const std::string literalXml = writeXml(R"(
begin model
begin compartments
    cell 3 4
end compartments
begin molecule types
    A()
end molecule types
begin seed species
    @cell:A() 0
end seed species
begin reaction rules
    @cell:A() -> @cell:A() 0.1
end reaction rules
end model
)");
    CHECK_THAT(literalXml, Catch::Matchers::ContainsSubstring("size=\"4\""));
    CHECK(literalXml.find("sizeExpression=") == std::string::npos);
    CHECK(literalXml.find("sizeParameter=") == std::string::npos);
}

TEST_CASE("XmlWriter parses single-colon prefix compartments in observables and rules") {
    // BNGL source uses the single-colon '@Comp:M()' prefix. The writer must
    // split it into a separate molecule name and compartment attribute rather
    // than folding it into a bogus name/compartment pair; native NFsim rejects
    // the malformed form. Both observables and reaction rules are covered, as
    // is the legacy molecule-suffix 'M()@Comp' spelling.
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin compartments
    cell 3 3
end compartments
begin molecule types
    M_A()
    M_D()
end molecule types
begin seed species
    @cell:M_A() 10
end seed species
begin observables
    Molecules A_obs @cell:M_A()
    Molecules D_obs M_D()@cell
end observables
begin reaction rules
    @cell:M_A() -> @cell:M_D() k1
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Pattern id=\"O1_P1\" automorphisms=\"1\" compartment=\"cell\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"O1_P1_M1\" name=\"M_A\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"O2_P1_M1\" name=\"M_D\" compartment=\"cell\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<ReactantPattern id=\"RR1_RP1\" compartment=\"cell\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"RR1_RP1_M1\" name=\"M_A\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<ProductPattern id=\"RR1_PP1\" compartment=\"cell\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Molecule id=\"RR1_PP1_M1\" name=\"M_D\">"));
    CHECK(xml.find("compartment=\"cell:M_A\"") == std::string::npos);
    CHECK(xml.find("name=\"\"") == std::string::npos);
}

TEST_CASE("XmlWriter serializes logical && and || as space-delimited boolean tests for NFsim") {
    const std::string xml = writeXml(R"(
begin model
begin parameters
    kA 2
    kB 0
    kD 0.7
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
    fAnd() = kA && kB
    fOr()  = kA || kB
    fObs() = Atot && kA
    fCmp() = if(kD > 0.5 && kA > 1, kA, kB)
    fNeg() = (-2)^kA
end functions
begin reaction rules
    A() -> 0 0.1
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>((kA!=0) and (kB!=0))</Expression>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>((kA!=0) or (kB!=0))</Expression>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>((Atot!=0) and (kA!=0))</Expression>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>if((((kD &gt; 0.5)!=0) and ((kA &gt; 1)!=0)),kA,kB)</Expression>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>((-2) ^ kA)</Expression>"));
    CHECK(xml.find("&amp;&amp;") == std::string::npos);
    CHECK(xml.find("||") == std::string::npos);
}

TEST_CASE("XmlWriter emits NumberPerQuantityUnit attribute on model") {
    const std::string xml = writeXml(R"(
setOption("NumberPerQuantityUnit",2)
begin model
begin parameters
    kf 0.01
    kr 0.1
end parameters
begin compartments
    EC 3 1
end compartments
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b)@EC 300
    B(a)@EC 300
end seed species
begin observables
    Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
    A(b)@EC + B(a)@EC <-> A(b!1)@EC.B(a!1)@EC kf, kr
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "NumberPerQuantityUnit=\"2\""));
}

TEST_CASE("XmlWriter preserves named bonds, unbound dots, compartment+scope prefixes, and _pi/_e/time expressions") {
    const std::string xml = writeXml(R"(
begin model
begin parameters
    k1 1.0
end parameters
begin compartments
    EC 3 1
end compartments
begin molecule types
    A(b,s~u~p)
    B(a)
end molecule types
begin seed species
    @EC:A(b!x,s~u).B(a!x) 10
    @EC:A(b.,s~u) 5
end seed species
begin functions
    f_const(x) = _pi() + _e() + time()
end functions
begin reaction rules
    R1: @EC:%x::A(b!x,s~u).B(a!x) -> @EC:A(b.,s~p) + @EC:B(a.) k1
    R2: @EC:%y:A(b.,s~u) -> @EC:A(b.,s~p) k1
end reaction rules
end model
)");
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Bond id=\"S1_B1\" site1=\"S1_M1_C1\" site2=\"S1_M2_C1\"/>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Component id=\"S2_M1_C1\" name=\"b\" numberOfBonds=\"0\"/>"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<ReactantPattern id=\"RR1_RP1\" label=\"x\" compartment=\"EC\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<ReactantPattern id=\"RR2_RP1\" label=\"y\" compartment=\"EC\">"));
    CHECK_THAT(xml, Catch::Matchers::ContainsSubstring(
        "<Expression>((_pi + _e) + time)</Expression>"));
    CHECK(xml.find("compartment=\"EC:%") == std::string::npos);
    CHECK(xml.find("name=\"b.\"") == std::string::npos);
    CHECK(xml.find("_pi()") == std::string::npos);
    CHECK(xml.find("_e()") == std::string::npos);
    CHECK(xml.find("time()") == std::string::npos);
}

TEST_CASE("BnglWriter::writeProtocol rejects newline injection in action values") {
    auto model = parser::parseModel(R"(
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
)");
    REQUIRE(model != nullptr);
    model->addProtocolAction(ast::Action{
        "setParameter",
        {{"target", "k"}, {"value", "1.0\nend protocol\nwriteFile({prefix=>\"pwn\"})"}}});
    CHECK_THROWS_AS(io::BnglWriter::write(*model), std::runtime_error);
}

TEST_CASE("ResolvedExpressionMathML handles non-finite literals, boolean coercion, and xor") {
    ast::Model rawModel;
    compile::CompiledModel emptyModel(rawModel);

    compile::ResolvedExpression nanExpr;
    nanExpr.kind = compile::ResolvedExpressionKind::Number;
    nanExpr.numberValue = std::numeric_limits<double>::quiet_NaN();
    CHECK_THAT(io::resolvedExpressionToMathML(nanExpr, emptyModel),
               Catch::Matchers::ContainsSubstring("<notanumber/>"));

    compile::ResolvedExpression posInf;
    posInf.kind = compile::ResolvedExpressionKind::Number;
    posInf.numberValue = std::numeric_limits<double>::infinity();
    CHECK_THAT(io::resolvedExpressionToMathML(posInf, emptyModel),
               Catch::Matchers::ContainsSubstring("<infinity/>"));

    compile::ResolvedExpression negInf;
    negInf.kind = compile::ResolvedExpressionKind::Number;
    negInf.numberValue = -std::numeric_limits<double>::infinity();
    const auto negInfXml = io::resolvedExpressionToMathML(negInf, emptyModel);
    CHECK_THAT(negInfXml, Catch::Matchers::ContainsSubstring("<minus/>"));
    CHECK_THAT(negInfXml, Catch::Matchers::ContainsSubstring("<infinity/>"));

    // if(x, 1, 2): numeric condition must be coerced to boolean (<neq/> x 0)
    compile::ResolvedExpression condNum;
    condNum.kind = compile::ResolvedExpressionKind::LocalRef;
    condNum.localName = "x";
    compile::ResolvedExpression one;
    one.kind = compile::ResolvedExpressionKind::Number;
    one.numberValue = 1.0;
    compile::ResolvedExpression two;
    two.kind = compile::ResolvedExpressionKind::Number;
    two.numberValue = 2.0;

    compile::ResolvedExpression ifExpr;
    ifExpr.kind = compile::ResolvedExpressionKind::BuiltinCall;
    ifExpr.builtin = compile::BuiltinFunction::If;
    ifExpr.arguments = {condNum, one, two};
    const auto ifXml = io::resolvedExpressionToMathML(ifExpr, emptyModel);
    CHECK_THAT(ifXml, Catch::Matchers::ContainsSubstring("<piecewise>"));
    CHECK_THAT(ifXml, Catch::Matchers::ContainsSubstring("<neq/>"));
    CHECK_THAT(ifXml, Catch::Matchers::ContainsSubstring("<ci>x</ci>"));

    // LogicalXor in numeric context must emit <xor/> wrapped in <piecewise>
    compile::ResolvedExpression xorExpr;
    xorExpr.kind = compile::ResolvedExpressionKind::Binary;
    xorExpr.binaryOp = compile::BinaryOp::LogicalXor;
    xorExpr.arguments = {condNum, one};
    const auto xorXml = io::resolvedExpressionToMathML(xorExpr, emptyModel);
    CHECK_THAT(xorXml, Catch::Matchers::ContainsSubstring("<xor/>"));
    CHECK_THAT(xorXml, Catch::Matchers::ContainsSubstring("<piecewise>"));

    // 0-arg Sum emits <cn>0</cn>, 1-arg Sum unwraps, 0-arg Max/Min throws
    compile::ResolvedExpression sum0;
    sum0.kind = compile::ResolvedExpressionKind::BuiltinCall;
    sum0.builtin = compile::BuiltinFunction::Sum;
    CHECK_THAT(io::resolvedExpressionToMathML(sum0, emptyModel),
               Catch::Matchers::ContainsSubstring("<cn>0</cn>"));

    compile::ResolvedExpression sum1;
    sum1.kind = compile::ResolvedExpressionKind::BuiltinCall;
    sum1.builtin = compile::BuiltinFunction::Sum;
    sum1.arguments = {condNum};
    const auto sum1Xml = io::resolvedExpressionToMathML(sum1, emptyModel);
    CHECK_THAT(sum1Xml, Catch::Matchers::ContainsSubstring("<ci>x</ci>"));
    CHECK(sum1Xml.find("<plus/>") == std::string::npos);

    compile::ResolvedExpression max0;
    max0.kind = compile::ResolvedExpressionKind::BuiltinCall;
    max0.builtin = compile::BuiltinFunction::Max;
    CHECK_THROWS_AS(io::resolvedExpressionToMathML(max0, emptyModel), std::invalid_argument);
}

TEST_CASE("ResolvedExpressionMathML covers symbols, operators, builtins, and SBML 0-arg FunctionRef") {
    const std::string src = R"bngl(
begin model
begin parameters
  k1 2.0
end parameters
begin compartments
  EC 3 10.0
end compartments
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  @EC:A(s~u) 5.0
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  zeroFn() = 42.0
  scaleFn(x) = k1 * x
end functions
begin reaction rules
  @EC:A(s~u) -> @EC:A(s~p) k1
end reaction rules
end model
)bngl";
    auto rawModel = parser::parseModel(src);
    REQUIRE(rawModel != nullptr);
    compile::CompiledModel compiled(*rawModel);

    auto num = [](double v) {
        compile::ResolvedExpression e;
        e.kind = compile::ResolvedExpressionKind::Number;
        e.numberValue = v;
        return e;
    };
    auto local = [](const std::string& name) {
        compile::ResolvedExpression e;
        e.kind = compile::ResolvedExpressionKind::LocalRef;
        e.localName = name;
        return e;
    };

    // XML escaping for all 5 special chars
    const auto escXml = io::resolvedExpressionToMathML(local("a&b<c>d\"e'f"), compiled);
    CHECK_THAT(escXml, Catch::Matchers::ContainsSubstring("&amp;"));
    CHECK_THAT(escXml, Catch::Matchers::ContainsSubstring("&lt;"));
    CHECK_THAT(escXml, Catch::Matchers::ContainsSubstring("&gt;"));
    CHECK_THAT(escXml, Catch::Matchers::ContainsSubstring("&quot;"));
    CHECK_THAT(escXml, Catch::Matchers::ContainsSubstring("&apos;"));

    // Symbol references: Parameter, Observable, Compartment, MoleculeType, 0-arg FunctionRef, 1-arg FunctionRef
    {
        compile::ResolvedExpression pRef;
        pRef.kind = compile::ResolvedExpressionKind::ParameterRef;
        pRef.symbol = compile::SymbolRef{compile::SymbolKind::Parameter, 0};
        CHECK_THAT(io::resolvedExpressionToMathML(pRef, compiled),
                   Catch::Matchers::ContainsSubstring("<ci>k1</ci>"));

        compile::ResolvedExpression oRef;
        oRef.kind = compile::ResolvedExpressionKind::ObservableRef;
        oRef.symbol = compile::SymbolRef{compile::SymbolKind::Observable, 0};
        CHECK_THAT(io::resolvedExpressionToMathML(oRef, compiled),
                   Catch::Matchers::ContainsSubstring("<ci>Atot</ci>"));

        compile::ResolvedExpression cRef;
        cRef.kind = compile::ResolvedExpressionKind::ParameterRef;
        cRef.symbol = compile::SymbolRef{compile::SymbolKind::Compartment, 0};
        CHECK_THAT(io::resolvedExpressionToMathML(cRef, compiled),
                   Catch::Matchers::ContainsSubstring("<ci>EC</ci>"));

        compile::ResolvedExpression mtRef;
        mtRef.kind = compile::ResolvedExpressionKind::ParameterRef;
        mtRef.symbol = compile::SymbolRef{compile::SymbolKind::MoleculeType, 0};
        CHECK_THAT(io::resolvedExpressionToMathML(mtRef, compiled),
                   Catch::Matchers::ContainsSubstring("<ci>A</ci>"));

        // 0-arg FunctionRef MUST emit <apply><ci>zeroFn</ci></apply> per SBML L3V2 rule 10219
        compile::ResolvedExpression f0Ref;
        f0Ref.kind = compile::ResolvedExpressionKind::FunctionRef;
        f0Ref.symbol = compile::SymbolRef{compile::SymbolKind::Function, 0};
        const auto f0Xml = io::resolvedExpressionToMathML(f0Ref, compiled);
        CHECK_THAT(f0Xml, Catch::Matchers::ContainsSubstring("<apply>"));
        CHECK_THAT(f0Xml, Catch::Matchers::ContainsSubstring("<ci>zeroFn</ci>"));
        CHECK_THAT(f0Xml, Catch::Matchers::ContainsSubstring("</apply>"));

        // 1-arg FunctionRef
        compile::ResolvedExpression f1Ref;
        f1Ref.kind = compile::ResolvedExpressionKind::FunctionRef;
        f1Ref.symbol = compile::SymbolRef{compile::SymbolKind::Function, 1};
        f1Ref.arguments = {local("x")};
        const auto f1Xml = io::resolvedExpressionToMathML(f1Ref, compiled);
        CHECK_THAT(f1Xml, Catch::Matchers::ContainsSubstring("<ci>scaleFn</ci>"));
        CHECK_THAT(f1Xml, Catch::Matchers::ContainsSubstring("<ci>x</ci>"));

        // Error guards on invalid symbol refs
        compile::ResolvedExpression missingSym;
        missingSym.kind = compile::ResolvedExpressionKind::ParameterRef;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(missingSym, compiled), std::invalid_argument);

        compile::ResolvedExpression outOfRangePop;
        outOfRangePop.kind = compile::ResolvedExpressionKind::ParameterRef;
        outOfRangePop.symbol = compile::SymbolRef{compile::SymbolKind::PopulationType, 99};
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(outOfRangePop, compiled), std::invalid_argument);
    }

    // TimeRef, empty LocalRef, ReactantCountRef, TableFunction, Unresolved
    {
        compile::ResolvedExpression tRef;
        tRef.kind = compile::ResolvedExpressionKind::TimeRef;
        CHECK_THAT(io::resolvedExpressionToMathML(tRef, compiled),
                   Catch::Matchers::ContainsSubstring("symbols/time"));

        compile::ResolvedExpression emptyLocal;
        emptyLocal.kind = compile::ResolvedExpressionKind::LocalRef;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(emptyLocal, compiled), std::invalid_argument);

        compile::ResolvedExpression rcRef;
        rcRef.kind = compile::ResolvedExpressionKind::ReactantCountRef;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(rcRef, compiled), std::invalid_argument);

        compile::ResolvedExpression tfRef;
        tfRef.kind = compile::ResolvedExpressionKind::TableFunction;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(tfRef, compiled), std::invalid_argument);

        compile::ResolvedExpression unres;
        unres.kind = compile::ResolvedExpressionKind::Unresolved;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(unres, compiled), std::invalid_argument);
    }

    // Unary ops: Plus, Negate, LogicalNot, malformed, unknown
    {
        compile::ResolvedExpression uPlus;
        uPlus.kind = compile::ResolvedExpressionKind::Unary;
        uPlus.unaryOp = compile::UnaryOp::Plus;
        uPlus.arguments = {local("x")};
        CHECK_THAT(io::resolvedExpressionToMathML(uPlus, compiled),
                   Catch::Matchers::ContainsSubstring("<ci>x</ci>"));

        compile::ResolvedExpression uNeg;
        uNeg.kind = compile::ResolvedExpressionKind::Unary;
        uNeg.unaryOp = compile::UnaryOp::Negate;
        uNeg.arguments = {local("x")};
        CHECK_THAT(io::resolvedExpressionToMathML(uNeg, compiled),
                   Catch::Matchers::ContainsSubstring("<minus/>"));

        compile::ResolvedExpression uNot;
        uNot.kind = compile::ResolvedExpressionKind::Unary;
        uNot.unaryOp = compile::UnaryOp::LogicalNot;
        uNot.arguments = {local("x")};
        const auto notXml = io::resolvedExpressionToMathML(uNot, compiled);
        CHECK_THAT(notXml, Catch::Matchers::ContainsSubstring("<not/>"));
        CHECK_THAT(notXml, Catch::Matchers::ContainsSubstring("<piecewise>"));

        compile::ResolvedExpression uUnk;
        uUnk.kind = compile::ResolvedExpressionKind::Unary;
        uUnk.unaryOp = compile::UnaryOp::Unknown;
        uUnk.arguments = {local("x")};
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(uUnk, compiled), std::invalid_argument);

        compile::ResolvedExpression uBad;
        uBad.kind = compile::ResolvedExpressionKind::Unary;
        uBad.unaryOp = compile::UnaryOp::Negate;
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(uBad, compiled), std::invalid_argument);
    }

    // All 15 supported Binary ops including Modulo -> <rem/>
    const std::vector<std::pair<compile::BinaryOp, std::string>> binCases = {
        {compile::BinaryOp::Add, "<plus/>"},
        {compile::BinaryOp::Subtract, "<minus/>"},
        {compile::BinaryOp::Multiply, "<times/>"},
        {compile::BinaryOp::Divide, "<divide/>"},
        {compile::BinaryOp::Modulo, "<rem/>"},
        {compile::BinaryOp::Power, "<power/>"},
        {compile::BinaryOp::Less, "<lt/>"},
        {compile::BinaryOp::LessEqual, "<leq/>"},
        {compile::BinaryOp::Greater, "<gt/>"},
        {compile::BinaryOp::GreaterEqual, "<geq/>"},
        {compile::BinaryOp::Equal, "<eq/>"},
        {compile::BinaryOp::NotEqual, "<neq/>"},
        {compile::BinaryOp::LogicalAnd, "<and/>"},
        {compile::BinaryOp::LogicalOr, "<or/>"},
        {compile::BinaryOp::LogicalXor, "<xor/>"},
    };
    for (const auto& [op, expectedTag] : binCases) {
        compile::ResolvedExpression b;
        b.kind = compile::ResolvedExpressionKind::Binary;
        b.binaryOp = op;
        b.arguments = {local("x"), num(2.0)};
        CHECK_THAT(io::resolvedExpressionToMathML(b, compiled),
                   Catch::Matchers::ContainsSubstring(expectedTag));
    }
    {
        compile::ResolvedExpression badBin;
        badBin.kind = compile::ResolvedExpressionKind::Binary;
        badBin.binaryOp = compile::BinaryOp::Unknown;
        badBin.arguments = {local("x"), num(1.0)};
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(badBin, compiled), std::invalid_argument);
    }

    // Constants and special builtins: Pi, E, Time, Log10, Log2, Sum(2+), Avg(0/1/2+)
    {
        auto call = [](compile::BuiltinFunction f, std::vector<compile::ResolvedExpression> args = {}) {
            compile::ResolvedExpression e;
            e.kind = compile::ResolvedExpressionKind::BuiltinCall;
            e.builtin = f;
            e.arguments = std::move(args);
            return e;
        };
        CHECK_THAT(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::Pi), compiled),
                   Catch::Matchers::ContainsSubstring("<pi/>"));
        CHECK_THAT(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::E), compiled),
                   Catch::Matchers::ContainsSubstring("<exponentiale/>"));
        CHECK_THAT(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::Time), compiled),
                   Catch::Matchers::ContainsSubstring("symbols/time"));

        const auto log10Xml = io::resolvedExpressionToMathML(
            call(compile::BuiltinFunction::Log10, {local("x")}), compiled);
        CHECK_THAT(log10Xml, Catch::Matchers::ContainsSubstring("<logbase><cn>10</cn></logbase>"));
        const auto log2Xml = io::resolvedExpressionToMathML(
            call(compile::BuiltinFunction::Log2, {local("x")}), compiled);
        CHECK_THAT(log2Xml, Catch::Matchers::ContainsSubstring("<logbase><cn>2</cn></logbase>"));
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::Log10), compiled),
                        std::invalid_argument);
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::If, {local("x")}), compiled),
                        std::invalid_argument);

        const auto sum2Xml = io::resolvedExpressionToMathML(
            call(compile::BuiltinFunction::Sum, {local("x"), num(3.0)}), compiled);
        CHECK_THAT(sum2Xml, Catch::Matchers::ContainsSubstring("<plus/>"));

        CHECK_THROWS_AS(io::resolvedExpressionToMathML(call(compile::BuiltinFunction::Avg), compiled),
                        std::invalid_argument);
        const auto avg1Xml = io::resolvedExpressionToMathML(
            call(compile::BuiltinFunction::Avg, {local("x")}), compiled);
        CHECK(avg1Xml.find("<divide/>") == std::string::npos);
        const auto avg2Xml = io::resolvedExpressionToMathML(
            call(compile::BuiltinFunction::Avg, {local("x"), num(4.0)}), compiled);
        CHECK_THAT(avg2Xml, Catch::Matchers::ContainsSubstring("<divide/>"));
        CHECK_THAT(avg2Xml, Catch::Matchers::ContainsSubstring("<plus/>"));
        CHECK_THAT(avg2Xml, Catch::Matchers::ContainsSubstring("<cn>2</cn>"));

        // All builtTag mappings including Factorial
        const std::vector<std::pair<compile::BuiltinFunction, std::string>> builtinCases = {
            {compile::BuiltinFunction::Abs, "<abs/>"},
            {compile::BuiltinFunction::Acos, "<arccos/>"},
            {compile::BuiltinFunction::Acosh, "<arccosh/>"},
            {compile::BuiltinFunction::Asin, "<arcsin/>"},
            {compile::BuiltinFunction::Asinh, "<arcsinh/>"},
            {compile::BuiltinFunction::Atan, "<arctan/>"},
            {compile::BuiltinFunction::Atanh, "<arctanh/>"},
            {compile::BuiltinFunction::Ceil, "<ceiling/>"},
            {compile::BuiltinFunction::Cos, "<cos/>"},
            {compile::BuiltinFunction::Cosh, "<cosh/>"},
            {compile::BuiltinFunction::Exp, "<exp/>"},
            {compile::BuiltinFunction::Factorial, "<factorial/>"},
            {compile::BuiltinFunction::Floor, "<floor/>"},
            {compile::BuiltinFunction::Ln, "<ln/>"},
            {compile::BuiltinFunction::Max, "<max/>"},
            {compile::BuiltinFunction::Min, "<min/>"},
            {compile::BuiltinFunction::Quotient, "<quotient/>"},
            {compile::BuiltinFunction::Rem, "<rem/>"},
            {compile::BuiltinFunction::Sin, "<sin/>"},
            {compile::BuiltinFunction::Sinh, "<sinh/>"},
            {compile::BuiltinFunction::Sqrt, "<root/>"},
            {compile::BuiltinFunction::Tan, "<tan/>"},
            {compile::BuiltinFunction::Tanh, "<tanh/>"},
        };
        for (const auto& [fn, expectedTag] : builtinCases) {
            const auto args = (fn == compile::BuiltinFunction::Quotient || fn == compile::BuiltinFunction::Rem)
                ? std::vector<compile::ResolvedExpression>{local("x"), num(2.0)}
                : std::vector<compile::ResolvedExpression>{local("x")};
            CHECK_THAT(io::resolvedExpressionToMathML(call(fn, args), compiled),
                       Catch::Matchers::ContainsSubstring(expectedTag));
        }

        // Unsupported builtin & missing-arg guards
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(
                            call(compile::BuiltinFunction::MRatio, {num(1.0), num(2.0), num(3.0)}), compiled),
                        std::invalid_argument);
        CHECK_THROWS_AS(io::resolvedExpressionToMathML(
                            call(compile::BuiltinFunction::Sin), compiled),
                        std::invalid_argument);
    }
}

TEST_CASE("EnergyDeltaPlan::tryArrheniusFactor avoids spurious overflow and underflow") {
    const auto planOverflowDelta = compile::energy::EnergyDeltaPlan::constant(1e308);
    const auto factor1 = planOverflowDelta.tryArrheniusFactor(0, 2.0, 1e308, /*isForward=*/true);
    REQUIRE(factor1.has_value());
    CHECK(*factor1 == Catch::Approx(std::exp(-2.0)).epsilon(1e-12));

    // Coefficient-dominated overflow: coeff * deltaG overflows, coeff / RT is exact
    const auto planOverflowCoeff = compile::energy::EnergyDeltaPlan::constant(2.0);
    const auto factor2 = planOverflowCoeff.tryArrheniusFactor(0, 1e308, 1e308, /*isForward=*/true);
    REQUIRE(factor2.has_value());
    CHECK(*factor2 == Catch::Approx(std::exp(-2.0)).epsilon(1e-12));

    // Intermediate product underflow: coeff * deltaG underflows to 0 while deltaG / RT is finite
    const auto planUnderflow = compile::energy::EnergyDeltaPlan::constant(1e-160);
    const auto factor3 = planUnderflow.tryArrheniusFactor(0, 1e-160, 1e-320, /*isForward=*/true);
    REQUIRE(factor3.has_value());
    CHECK(*factor3 == Catch::Approx(std::exp(-1.0)).epsilon(1e-12));
}

TEST_CASE("reactantUnitConversionFactor avoids intermediate overflow and rejects non-positive sizes") {
    // Anchor first volume (1.0), remaining volumes: 1e200 * 1e200 * 1e-300 = 1e100 => factor 1e-100
    const std::vector<compile::ReactantCompartment> extreme = {
        {3, 1.0}, {3, 1e200}, {3, 1e200}, {3, 1e-300}};
    const auto factor = compile::reactantUnitConversionFactor(extreme);
    REQUIRE(factor.has_value());
    CHECK(*factor == Catch::Approx(1e-100).epsilon(1e-10));

    CHECK_THROWS_AS(
        compile::reactantUnitConversionFactor({{3, 1.0}, {3, 0.0}}),
        std::invalid_argument);
    CHECK_THROWS_AS(
        compile::reactantUnitConversionFactor({{3, 1.0}, {3, -2.0}}),
        std::invalid_argument);
    CHECK_THROWS_AS(
        compile::reactantUnitConversionFactor(
            {{3, 1.0}, {3, std::numeric_limits<double>::quiet_NaN()}}),
        std::invalid_argument);
}

TEST_CASE("NfsimRNG::random_int guards max <= min without underflow and preserves RNG advancement") {
    NFcore::NfsimRNG rngA(12345UL);
    NFcore::NfsimRNG rngB(12345UL);

    // max < min must not underflow unsigned long and must return min
    CHECK(rngA.random_int(5, 2) == 5);
    // Stream advancement must match a single rand_half_open draw
    (void)rngB.rand_half_open();
    CHECK(rngA.rand_int32() == rngB.rand_int32());

    // max == min returns min and advances RNG once
    CHECK(rngA.random_int(0, 0) == 0);
    (void)rngB.rand_half_open();
    CHECK(rngA.rand_int32() == rngB.rand_int32());

    // Normal range [10, 20)
    for (int i = 0; i < 100; ++i) {
        const int v = rngA.random_int(10, 20);
        CHECK(v >= 10);
        CHECK(v < 20);
    }
}

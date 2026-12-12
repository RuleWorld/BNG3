#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>

#include "units/Unit.hpp"

using bng::units::BaseUnit;
using bng::units::ConversionContext;
using bng::units::UnitSystem;
using bng::units::conversionFactor;
using bng::units::dimensionallyCompatible;

TEST_CASE("standard units parse with SBML-compatible dimensions") {
    UnitSystem units;
    const auto concentration = units.parse("nM");
    const auto inverseRate = units.parse("s^-1");
    const auto compound = units.parse("1/(uM*s)");

    REQUIRE(concentration);
    REQUIRE(inverseRate);
    REQUIRE(compound);
    CHECK(concentration.unit->dimension == bng::units::Dimension {1, -3, 0});
    CHECK(inverseRate.unit->dimension == bng::units::Dimension {0, 0, -1});
    CHECK(compound.unit->dimension == bng::units::Dimension {-1, 3, -1});
    CHECK(concentration.unit->exponent(BaseUnit::Mole) == 1);
    CHECK(inverseRate.unit->exponent(BaseUnit::Second) == -1);
}

TEST_CASE("compatible metric units convert without runtime unit objects") {
    UnitSystem units;
    const auto nM = units.parse("nM");
    const auto uM = units.parse("uM");
    const auto fL = units.parse("fL");
    const auto litre = units.parse("litre");

    REQUIRE(nM);
    REQUIRE(uM);
    REQUIRE(fL);
    REQUIRE(litre);
    CHECK(dimensionallyCompatible(*nM.unit, *uM.unit));
    CHECK(conversionFactor(*nM.unit, *uM.unit).factor.value() == Catch::Approx(1e-3));
    CHECK(conversionFactor(*uM.unit, *nM.unit).factor.value() == Catch::Approx(1e3));
    CHECK(conversionFactor(*fL.unit, *litre.unit).factor.value() == Catch::Approx(1e-15));
}

TEST_CASE("mole and item conversion requires an explicit bridge") {
    UnitSystem units;
    const auto molar = units.parse("M^-1*s^-1");
    const auto count = units.parse("item^-1*litre*s^-1");

    REQUIRE(molar);
    REQUIRE(count);
    CHECK(dimensionallyCompatible(*molar.unit, *count.unit));
    CHECK_FALSE(conversionFactor(*molar.unit, *count.unit));

    ConversionContext context;
    context.numberPerQuantityUnit = 6.022e23;
    const auto converted = conversionFactor(*molar.unit, *count.unit, context);
    REQUIRE(converted);
    CHECK(converted.factor.value() == Catch::Approx(1.0 / 6.022e23));
}

TEST_CASE("unknown unit names are rejected only in unit context") {
    UnitSystem units;
    const auto result = units.parse("not_a_unit");
    CHECK_FALSE(result);
    CHECK(result.error.find("unknown unit") != std::string::npos);
}

TEST_CASE("custom unit definitions resolve through the same algebra") {
    UnitSystem units;
    const auto defined = units.define("per_nM_s", "nM^-1*s^-1");
    const auto parsed = units.parse("per_nM_s");

    REQUIRE(defined);
    REQUIRE(parsed);
    CHECK(parsed.unit->dimension == bng::units::Dimension {-1, 3, -1});
    CHECK(parsed.unit->name == "per_nM_s");
}

TEST_CASE("explicit compartment context converts concentrations and rate constants") {
    UnitSystem units;
    const auto concentration = units.parse("M");
    const auto micromolar = units.parse("uM");
    const auto volume = units.parse("fL");
    const auto bimolecular = units.parse("M^-1*s^-1");
    REQUIRE(concentration);
    REQUIRE(micromolar);
    REQUIRE(volume);
    REQUIRE(bimolecular);

    ConversionContext context;
    context.numberPerQuantityUnit = 6.02214076e23;
    context.compartmentVolume = 1.0;
    context.volumeUnit = *volume.unit;

    const auto concentrationValue = bng::units::concentrationToItemAmount(
        1.0, *concentration.unit, 1.0, *volume.unit, context);
    REQUIRE(concentrationValue);
    CHECK(*concentrationValue.factor == Catch::Approx(6.02214076e8));

    const auto converted = bng::units::convertValue(
        1.0, *concentration.unit, *micromolar.unit, context);
    REQUIRE(converted);
    CHECK(*converted.factor == Catch::Approx(1.0e6));

    const auto stochastic = bng::units::stochasticRateFactor(
        *bimolecular.unit, 2, context);
    REQUIRE(stochastic);
    CHECK(*stochastic.factor == Catch::Approx(1.0e15 / 6.02214076e23));
}

TEST_CASE("context-dependent conversion fails closed without a volume") {
    UnitSystem units;
    const auto bimolecular = units.parse("M^-1*s^-1");
    REQUIRE(bimolecular);

    ConversionContext context;
    context.numberPerQuantityUnit = 6.02214076e23;
    const auto result = bng::units::stochasticRateFactor(*bimolecular.unit, 2, context);
    CHECK_FALSE(result);
    CHECK(result.error.find("compartment volume") != std::string::npos);
}

TEST_CASE("bimolecular count-rate conversion rejects incompatible dimensions") {
    UnitSystem units;
    const auto molarZeroOrderRate = units.parse("M/second");
    const auto volume = units.parse("fL");
    REQUIRE(molarZeroOrderRate);
    REQUIRE(volume);

    ConversionContext context;
    context.numberPerQuantityUnit = 6.02214076e23;
    context.compartmentVolume = 1.0;
    context.volumeUnit = *volume.unit;

    const auto result =
        bng::units::stochasticRateFactor(*molarZeroOrderRate.unit, 2, context);
    CHECK_FALSE(result);
    CHECK(result.error.find("incompatible dimensions") != std::string::npos);
}

TEST_CASE("overflowing unit exponent fails cleanly without integer UB") {
    UnitSystem units;
    const auto huge = units.parse("s^99999999999999999999");
    CHECK_FALSE(huge);
    const auto hugeNeg = units.parse("s^-99999999999999999999");
    CHECK_FALSE(hugeNeg);
}

TEST_CASE("conversionFactor avoids premature intermediate overflow via log-space fallback") {
    bng::units::Unit from;
    from.dimension = {1, 0, 0};
    from.baseExponents[BaseUnit::Mole] = 1;
    from.factor = 1e-200;

    bng::units::Unit to;
    to.dimension = {1, 0, 0};
    to.baseExponents[BaseUnit::Item] = 1;
    to.factor = 1e200;

    // Direct (from.factor / to.factor) underflows to 0.0 while bridge = 1e200
    // leaves a finite combined factor 1e-200 (wait: 1e-400 * 1e200 = 1e-200).
    ConversionContext context;
    context.numberPerQuantityUnit = 1e200;
    const auto converted = conversionFactor(from, to, context);
    REQUIRE(converted);
    CHECK(*converted.factor == Catch::Approx(1e-200).epsilon(1e-12));

    // Subnormal intermediate (from.factor / to.factor = 1e-320) must also fall
    // back to log-space rather than losing ~40 bits of mantissa precision.
    bng::units::Unit subFrom = from;
    subFrom.factor = 1e-200;
    bng::units::Unit subTo = to;
    subTo.factor = 1e120;
    ConversionContext subCtx;
    subCtx.numberPerQuantityUnit = 1e300;
    const auto subConverted = conversionFactor(subFrom, subTo, subCtx);
    REQUIRE(subConverted);
    CHECK(*subConverted.factor == Catch::Approx(1e-20).epsilon(1e-12));
}

TEST_CASE("concentrationToItemAmount handles extreme cancelling factors without throwing") {
    UnitSystem units;
    const auto molar = units.parse("M");
    const auto litre = units.parse("litre");
    REQUIRE(molar);
    REQUIRE(litre);

    ConversionContext context;
    context.numberPerQuantityUnit = 1e-200;
    // value * volume = 1e400 overflows double, but multiplied by factor (1e-200) is 1e200.
    const auto converted = bng::units::concentrationToItemAmount(
        1e200, *molar.unit, 1e200, *litre.unit, context);
    REQUIRE(converted);
    CHECK(*converted.factor == Catch::Approx(1e200).epsilon(1e-12));

    const auto zeroConverted = bng::units::concentrationToItemAmount(
        0.0, *molar.unit, 1.0, *litre.unit, context);
    REQUIRE(zeroConverted);
    CHECK(*zeroConverted.factor == 0.0);

    // value * volume = 1e-400 underflows to 0.0, but multiplied by factor (1e200) is 1e-200.
    ConversionContext underflowCancelCtx;
    underflowCancelCtx.numberPerQuantityUnit = 1e200;
    const auto underflowCancel = bng::units::concentrationToItemAmount(
        1e-200, *molar.unit, 1e-200, *litre.unit, underflowCancelCtx);
    REQUIRE(underflowCancel);
    CHECK(*underflowCancel.factor == Catch::Approx(1e-200).epsilon(1e-12));
}

TEST_CASE("stochasticRateFactor combines volume scale before exponentiation and reports underflow") {
    UnitSystem units;
    const auto volume = units.parse("fL");  // factor = 1e-18 m^3
    REQUIRE(volume);

    // 20-molecular concentration rate unit: M^-19 * s^-1.
    // Physical volume = 1e15 fL = 1e-3 m^3 = 1 L, so (1e15 * 1e-18)^-19 = 1e57 is finite,
    // even though (1e-18)^-19 = 1e342 would overflow double on its own.
    const auto highOrderRate = units.parse("M^-19*s^-1");
    REQUIRE(highOrderRate);

    ConversionContext context;
    context.numberPerQuantityUnit = 1.0;
    context.compartmentVolume = 1e15;
    context.volumeUnit = *volume.unit;

    const auto result = bng::units::stochasticRateFactor(*highOrderRate.unit, 20, context);
    REQUIRE(result);
    CHECK(*result.factor == Catch::Approx(1.0).epsilon(1e-11));

    // Extreme bridge causing underflow to 0.0 must fail closed instead of returning 0.0.
    ConversionContext underflowCtx = context;
    underflowCtx.numberPerQuantityUnit = 1e100;
    const auto underflow = bng::units::stochasticRateFactor(*highOrderRate.unit, 20, underflowCtx);
    CHECK_FALSE(underflow);

    // Zeroth-order concentration rate (M/s -> item/s) with subnormal physicalVolume
    // (1e-300 * 1e-18 = 1e-318) must use log-space to retain full double precision.
    const auto zeroOrderRate = units.parse("M/s");
    REQUIRE(zeroOrderRate);
    ConversionContext subnormalVolCtx;
    subnormalVolCtx.compartmentVolume = 1e-300;
    subnormalVolCtx.volumeUnit = *volume.unit;
    subnormalVolCtx.numberPerQuantityUnit = 1e300;
    const auto zeroOrderResult =
        bng::units::stochasticRateFactor(*zeroOrderRate.unit, 0, subnormalVolCtx);
    REQUIRE(zeroOrderResult);
    // M/s = 1e3 mol/(m^3*s), volume = 1e-318 m^3, bridge = 1e300 item/mol -> 1e-15 item/s.
    CHECK(*zeroOrderResult.factor == Catch::Approx(1e-15).epsilon(1e-12));
}

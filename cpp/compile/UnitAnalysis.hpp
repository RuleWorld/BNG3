#pragma once

#include <map>
#include <optional>
#include <string>
#include <vector>

#include "Capabilities.hpp"
#include "units/Unit.hpp"

namespace bng::ast { class Expression; class Model; }

namespace bng::compile {

class CompiledModel;

enum class UnitMode {
    Off,
    Permissive,
    Strict,
};

UnitMode unitMode(const ast::Model& model);

// Scale factor (seconds per declared model time unit) for converting between
// the physical second clock used by simulation backends and the model's
// declared `timeUnits` (e.g. 60.0 for `minute`, 1.0 when unset or `second`).
double timeUnitToSeconds(const ast::Model& model);

// Resolve setOption("NumberPerQuantityUnit", value) as either a numeric
// literal or the name of a defined constant parameter (matching BNG2).
// Returns std::nullopt when the option is unset. When set to an invalid,
// undefined, non-finite, or non-positive value, populates *error (if non-null)
// and returns std::nullopt.
std::optional<double> resolveNumberPerQuantityUnit(
    const ast::Model& model,
    std::string* error = nullptr);
std::optional<double> resolveNumberPerQuantityUnit(
    const CompiledModel& model,
    std::string* error = nullptr);

struct UnitAnalysisResult {
    UnitMode mode = UnitMode::Off;
    bool enabled = false;
    double timeUnitToSeconds = 1.0;
    std::map<std::string, units::Unit> inferredParameters;
    std::map<std::string, units::Unit> inferredExpressions;
    std::vector<Diagnostic> diagnostics;
};

UnitAnalysisResult analyzeUnits(const ast::Model& model);

// Infer the physical unit of an arbitrary expression in the context of `model`.
// Returns std::nullopt if no unit can be inferred (e.g. purely dimensionless/untyped).
std::optional<units::Unit> inferExpressionUnit(
    const ast::Model& model,
    const ast::Expression& expr);

} // namespace bng::compile

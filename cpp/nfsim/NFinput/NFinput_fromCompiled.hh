#pragma once

#include <filesystem>
#include <functional>
#include <map>
#include <string>

namespace bng::compile { class CompiledModel; struct ResolvedExpression; }
namespace NFcore {
class CompositeFunction;
class GlobalFunction;
class LocalFunction;
class System;
}

namespace NFinput {

// Backend-facing declaration builders. These consume only the immutable
// BioNetGen compile contract and deliberately know nothing about parser/AST
// ownership. More NFsim sections can migrate behind this seam independently.
bool addOptionsFromCompiled(const bng::compile::CompiledModel& model,
                            NFcore::System* system, bool verbose);
bool addParametersFromCompiled(const bng::compile::CompiledModel& model,
                               NFcore::System* system,
                               std::map<std::string, double>& parameters,
                               bool verbose);
bool addCompartmentsFromCompiled(const bng::compile::CompiledModel& model,
                                 NFcore::System* system, bool verbose);
bool addMoleculeTypesFromCompiled(const bng::compile::CompiledModel& model,
                                  NFcore::System* system,
                                  std::map<std::string, int>& allowedStates,
                                  bool verbose);

bool addObservablesFromCompiled(const bng::compile::CompiledModel& model,
                                NFcore::System* system,
                                bool verbose,
                                int& suggestedTraversalLimit);

bool addSpeciesFromCompiledWithOverrides(
    const bng::compile::CompiledModel& model,
    NFcore::System* system,
    bool verbose,
    const std::map<std::string, double>& seedAmountOverrides);

bool addSpeciesFromCompiled(const bng::compile::CompiledModel& model,
                            NFcore::System* system, bool verbose);

bool addEnergyPatternsFromCompiled(const bng::compile::CompiledModel& model,
                                   NFcore::System* system, bool verbose);

bool addReactionRulesFromCompiled(
    const bng::compile::CompiledModel& model,
    NFcore::System* system,
    bool blockSameComplexBinding,
    bool verbose,
    int& suggestedTraversalLimit,
    const std::filesystem::path& sourcePath = {},
    std::string* unsupportedReason = nullptr);

bool addFunctionsFromCompiled(const bng::compile::CompiledModel& model,
                              NFcore::System* system, bool verbose,
                              const std::filesystem::path& sourcePath = {},
                              std::string* unsupportedReason = nullptr);

// Evaluate a constant finite nonnegative delay duration from a compiled expression.
// Rejects state-, time-, local-, or table-dependent durations and negative values.
bool evaluateConstantNonNegativeDelay(
    const bng::compile::CompiledModel& model,
    const bng::compile::ResolvedExpression& tauExpression,
    double& outValue,
    std::string& diagnostic,
    std::unordered_map<std::string, bng::compile::ResolvedExpression>* outHelperFuncs = nullptr);

// Validate and register a `delay(expr, tau)` call as a delay slot on `system`.
// If `tau == 0.0`, sets `outIsZeroLag = true` so callers lower `expr` directly.
bool registerCompiledDelayCall(
    const bng::compile::CompiledModel& model,
    const bng::compile::ResolvedExpression& delayCall,
    NFcore::System* system,
    std::string& outSlotName,
    bool& outIsZeroLag,
    std::string& diagnostic);

// Shared by the compiled function and reaction-rate builders.  Keep TFUN
// execution metadata in the semantic expression tree; callers provide the
// already-created NFsim function object that owns the live counter.
bool configureTableFunctionFromCompiled(
    const bng::compile::CompiledModel& model,
    const bng::compile::ResolvedExpression& table,
    const std::filesystem::path& sourcePath,
    NFcore::System* system,
    NFcore::GlobalFunction* global,
    NFcore::CompositeFunction* composite,
    NFcore::LocalFunction* local,
    std::string& diagnostic);

// Build a live parameter-map evaluator for a parameter-only compiled expression
// (returns empty std::function if the expression has no parameter references or
// depends on non-parameter runtime symbols).
std::function<double(const std::map<std::string, double>&)>
makeLiveCompiledParamEvaluator(
    const bng::compile::CompiledModel& model,
    const bng::compile::ResolvedExpression& expression);

std::function<double()>
makeLiveCompiledSystemEvaluator(
    const bng::compile::CompiledModel& model,
    const bng::compile::ResolvedExpression& expression,
    NFcore::System* system);

} // namespace NFinput

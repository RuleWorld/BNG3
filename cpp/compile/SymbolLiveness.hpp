#pragma once

#include <cstddef>
#include <string>
#include <unordered_set>
#include <vector>

namespace bng::ast { class Model; }
namespace bng::engine { struct GeneratedNetwork; }

namespace bng::compile {

struct LivenessDiagnostic {
    std::string severity = "warning";
    std::string code; // "UNUSED_PARAMETER", "UNUSED_FUNCTION", "UNUSED_MOLECULE_TYPE", "UNUSED_COMPARTMENT", "DEAD_RULE"
    std::string message;
    std::string entity;
};

struct DeadRuleInfo {
    std::size_t ruleIndex = 0;
    std::string ruleName;
    std::size_t generatedReactionCount = 0;
};

struct SymbolLivenessReport {
    std::unordered_set<std::string> liveParameters;
    std::unordered_set<std::string> liveFunctions;
    std::unordered_set<std::string> liveMoleculeTypes;
    std::unordered_set<std::string> liveCompartments;

    std::vector<std::string> unusedParameters;
    std::vector<std::string> unusedFunctions;
    std::vector<std::string> unusedMoleculeTypes;
    std::vector<std::string> unusedCompartments;
    std::vector<DeadRuleInfo> deadRules;
    std::vector<LivenessDiagnostic> diagnostics;
};

struct PruneOptions {
    bool pruneUnusedParameters = true;
    bool pruneUnusedFunctions = true;
    bool pruneUnusedMoleculeTypes = true;
    bool pruneUnusedCompartments = true;
    bool pruneDeadRules = false; // requires GeneratedNetwork
};

class SymbolLiveness {
public:
    // Exact AST-based transitive symbol liveness analysis.
    // Optionally checks structural dead rules when `network` is provided.
    static SymbolLivenessReport analyze(
        const ast::Model& model,
        const engine::GeneratedNetwork* network = nullptr);

    // Explicit opt-in BNGL pruning utility: removes unused symbols (and optionally
    // structurally dead rules) from a BNGL source string while preserving live semantics.
    static std::string pruneBngl(
        const std::string& bnglSource,
        const PruneOptions& options = {},
        const engine::GeneratedNetwork* network = nullptr);
};

} // namespace bng::compile
